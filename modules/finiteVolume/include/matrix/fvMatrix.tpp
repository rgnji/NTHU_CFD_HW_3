#pragma once

#include "matrix/fvMatrix.h"
#include "field/Field.h"
#include "field/volField.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"
#include "utility/Patch.h"
#include "utility/VectorSpace.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type>::fvMatrix(volField<Type>& psi)
:
    lduMatrix(psi.mesh()),
    psi_(psi),
    source_(psi.mesh().nCells())
{
    for (int p = 0; p < psi.boundary().size(); p++)
    {
        const auto& pf = *(psi.boundary().at(p));
        Field<Type> zero(pf.patch().nFaces());

        internalCoeffs_.push_back(zero);
        boundaryCoeffs_.push_back(zero);
    }
}


template<class Type>
fvMatrix<Type>::fvMatrix
(
    const lduMatrix& matrix,
    volField<Type>& psi,
    const Field<Field<Type>>& internalCoeffs,
    const Field<Field<Type>>& boundaryCoeffs,
    const Field<Type>& source
)
:
    lduMatrix(matrix),
    psi_(psi),
    internalCoeffs_(internalCoeffs),
    boundaryCoeffs_(boundaryCoeffs),
    source_(source)
{}


// * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * //

template<class Type>
void fvMatrix<Type>::saveDiag()
{
    copyDiag_ = this->diag();
}


template<class Type>
void fvMatrix<Type>::correctCmpt(int n)
{
    this->diagList() = copyDiag_;

    const orthoSquareMesh& mesh = psi_.mesh();

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            this->diagList()[owner] += 
                component(internalCoeffs_[p][f], n);
        }
    }
}


template<class Type>
Field<double> fvMatrix<Type>::sourceCmpt(int n) const
{
    const orthoSquareMesh& mesh = psi_.mesh();
    Field<double> nCmpt(source_.component(n));

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            nCmpt[owner] += component(boundaryCoeffs_[p][f], n);
        }
    }

    return nCmpt;
}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
void fvMatrix<Type>::clearSource()
{
    for (int k = 0; k < source_.size(); k++)
        source_[k] = pTraits<Type>::zero;
}


template<class Type>
linearSolver::SolverPerformance fvMatrix<Type>::solve()
{
    const Dictionary& dict = psi_.mesh().dict();
    std::vector<linearSolver::SolverPerformance> list;
    linearSolver::SolverPerformance result;

    const std::unique_ptr<linearSolver> solver = linearSolver::New
    (
        dict.subDict("linearSolver").get<std::string>("solver"),
        dict.subDict("linearSolver").subDict("convergence")
    );

    saveDiag();

    for (int i = 0; i < pTraits<Type>::nComponents; i++)
    {
        correctCmpt(i);
        std::vector<double> x(psi_.component(i).field());
        std::vector<double> b(sourceCmpt(i).field());

        linearSolver::SolverPerformance tmp = solver->solve
        (
            *this, 
            x, 
            b
        );
        
        for (int c = 0; c < psi_.size(); c++)
        {
            component(psi_[c], i) = x[c];
        }

        std::cout << "Solving for "
                  << psi_.name() + std::string(pTraits<Type>::componentNames[i])
                  << ", Initial residual = " << tmp.initialResidual
                  << ", Final residual = " << tmp.finalResidual
                  << ", No Iterations " << tmp.nIterations
                  << "\n";

        list.push_back(tmp);
    }

    this->diagList() = copyDiag_;
    psi_.correctBoundaryConditions();

    result = list[0];
    for (int i = 1; i < pTraits<Type>::nComponents; i++)
    {
        if (list[i].initialResidual > result.initialResidual)
            result.initialResidual = list[i].initialResidual;

        if (list[i].finalResidual > result.finalResidual)
            result.finalResidual = list[i].finalResidual;
        
        if (list[i].nIterations > result.nIterations)
            result.nIterations = list[i].nIterations;
    }
    for (int i = 0; i < pTraits<Type>::nComponents; i++)
        if (!list[i].converged)
        {
            result.converged = list[i].converged;
            break;
        }

    return result;
}


template<class Type>
void fvMatrix<Type>::relax()
{
    const orthoSquareMesh& mesh = psi_.mesh();
    const Dictionary& dict = mesh.dict();

    int nCells = mesh.nCells();
    int nFaces = mesh.nInternalFaces();
    const auto& owner = mesh.owner();
    const auto& nbr = mesh.neighbor();

    double alpha = dict.subDict("relax").get<double>(psi_.name());
    std::vector<double> offDiag(nCells, 0.0);

    for (int f = 0; f < nFaces; f++)
    {
        int ownerIndex = owner[f];
        int nbrIndex = nbr[f];

        offDiag[ownerIndex] += std::abs(this->upper()[f]);
        offDiag[nbrIndex] += std::abs(this->lower()[f]);
    }

    for (int c = 0; c < nCells; c++)
    {
        double D = std::max
        (
            std::abs(this->diag()[c]), 
            offDiag[c]
        ) / alpha;
        
        source_[c] += (D - this->diag()[c]) * psi_[c];
        this->diagList()[c] = D;
    }
}


template<class Type>
volField<double> fvMatrix<Type>::A() const
{
    const orthoSquareMesh& mesh = psi_.mesh();
    volField<double> res
    (
        "A", 
        mesh, 
        this->diag(), 
        "extrapolatedCalculated"
    );  

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);
            res[owner] += average(internalCoeffs_[p][f]);
        }
    }

    res /= mesh.V();
    res.correctBoundaryConditions();

    return res;
}


template<class Type>
volField<Type> fvMatrix<Type>::H() const
{
    const orthoSquareMesh& mesh = psi_.mesh();
    volField<Type> res
    (
        "H",
        mesh,
        source_,
        "extrapolatedCalculated"
    );

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);

        res[owner] -= this->upper()[f] * psi_[nbr];
        res[nbr] -= this->lower()[f] * psi_[owner];
    }

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);
            res[owner] += boundaryCoeffs_[p][f];
        }
    }

    res /= mesh.V();
    res.correctBoundaryConditions();

    return res;
}


template<class Type>
surfaceField<Type> fvMatrix<Type>::flux() const
{
    const orthoSquareMesh& mesh(psi_.mesh());
    surfaceField<Type> flux(mesh);

    for (int f = 0; f < mesh.nInternalFaces(); f++)
        flux[f] = 
            this->upper()[f] * psi_[mesh.neighbor(f)] 
          - this->lower()[f] * psi_[mesh.owner(f)];

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch(mesh.patch(p));
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            const int owner = patch.faceCells(f);
            flux[start + f] = 
                internalCoeffs()[p][f] * psi_[owner] - boundaryCoeffs()[p][f];
        }
    }

    return flux;
}


template<class Type>
void fvMatrix<Type>::setReference
(
    int celli, 
    const Type &value, 
    bool forceReference
)
{
    if (celli < 0) return;
    if (!forceReference && !psi_.needReference()) return;

    double& d = this->diagList()[celli];
    this->sourceList()[celli] += d * value;
    d += d;  
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type>& fvMatrix<Type>::operator+=(const fvMatrix<Type> &B)
{
    lduMatrix::operator+=(B);

    internalCoeffs_ += B.internalCoeffs_;
    boundaryCoeffs_ += B.boundaryCoeffs_;
    source_ += B.source_;

    return *this;
}


template<class Type>
fvMatrix<Type>& fvMatrix<Type>::operator-=(const fvMatrix<Type> &B)
{
    lduMatrix::operator-=(B);

    internalCoeffs_ -= B.internalCoeffs_;
    boundaryCoeffs_ -= B.boundaryCoeffs_;
    source_ -= B.source_;

    return *this;
}


template<class Type>
fvMatrix<Type>& fvMatrix<Type>::operator*=(const double &s)
{
    lduMatrix::operator*=(s);

    internalCoeffs_ *= s;
    boundaryCoeffs_ *= s;
    source_ *= s;

    return *this;
}


template<class Type>
fvMatrix<Type> fvMatrix<Type>::operator-() const &
{
    return fvMatrix<Type>
    (
        lduMatrix::operator-(),
        this->psi_,
        - internalCoeffs_,
        - boundaryCoeffs_,
        - source_
    );
}


template<class Type>
fvMatrix<Type> fvMatrix<Type>::operator-() &&
{
    static_cast<lduMatrix&&>(*this).lduMatrix::operator-();

    internalCoeffs_ *= -1;
    boundaryCoeffs_ *= -1;
    source_ *= -1;

    return std::move(*this);
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type> operator+(fvMatrix<Type> A, const fvMatrix<Type>& B)
{
    A += B;
    return A;
}


template<class Type>
fvMatrix<Type> operator-(fvMatrix<Type> A, const fvMatrix<Type>& B)
{
    A -= B;
    return A;
}


template<class Type>
fvMatrix<Type> operator==(fvMatrix<Type> A, const volField<Type>& B)
{
    A.sourceList() += (B * B.mesh().V());
    return A;
}