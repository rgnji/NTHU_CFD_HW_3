#pragma once

#include "matrix/fvMatrix.h"
#include "field/Field.h"
#include "field/volField.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"
#include "utility/Patch.h"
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


template<class Type>
fvMatrix<Type>::fvMatrix(fvMatrix<Type>& matrix)
:
    lduMatrix(matrix),
    psi_(matrix.psi_),
    internalCoeffs_(matrix.internalCoeffs_),
    boundaryCoeffs_(matrix.boundaryCoeffs_),
    source_(matrix.source_)
{}


template<class Type>
fvMatrix<Type>::fvMatrix(fvMatrix<Type>&& matrix)
:
    lduMatrix(matrix),
    psi_(matrix.psi_),
    internalCoeffs_(matrix.internalCoeffs_),
    boundaryCoeffs_(matrix.boundaryCoeffs_),
    source_(matrix.source_)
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
                pTraits<Type>::component(internalCoeffs_[p][f], n);
        }
    }
}


template<class Type>
Field<Type> fvMatrix<Type>::sourceCmpt(int n) const
{
    const orthoSquareMesh& mesh = psi_.mesh();
    Field<Type> nCmpt(source_.size());

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            nCmpt[owner] = 
                source_[owner]
              + pTraits<Type>::component(boundaryCoeffs_[p][f], n);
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
        dict.template get<std::string>("linearSolver"), 
        dict
    );

    saveDiag();

    for (int i = 0; i < pTraits<Type>::nComponents; i++)
    {
        linearSolver::SolverPerformance tmp = solver->solve
        (
            correctCmpt(i), 
            psi_.component(i), 
            sourceCmpt(i)
        );

        std::cout << "Solving for "
                  << psi_.name() + pTraits<Type>::compStr(i)
                  << "Initial Residual = " << tmp.initialResidual
                  << "Iteration = " << tmp.nIterations
                  << "\n";

        list.push_back(tmp);
    }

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
fvMatrix<Type> operator+(const fvMatrix<Type>& A, const fvMatrix<Type>& B)
{
    return fvMatrix<Type>
    (
        static_cast<lduMatrix>(A) + static_cast<lduMatrix>(B),
        A.psi_,
        A.internalCoeffs_ + B.internalCoeffs_,
        A.boundaryCoeffs_ + B.boundaryCoeffs_,
        A.source_ + B.source_
    );
}


template<class Type>
fvMatrix<Type> operator+(fvMatrix<Type>&& A, const fvMatrix<Type>& B)
{
    return std::move(A += B);
}


template<class Type>
fvMatrix<Type> operator+(const fvMatrix<Type>& A, fvMatrix<Type>&& B)
{
    return std::move(B += A);
}


template<class Type>
fvMatrix<Type> operator+(fvMatrix<Type>&& A, fvMatrix<Type>&& B)
{
    return std::move(A += B);
}


template<class Type>
fvMatrix<Type> operator-(const fvMatrix<Type>& A, const fvMatrix<Type>& B)
{
    return fvMatrix<Type>
    (
        static_cast<lduMatrix>(A) + static_cast<lduMatrix>(B),
        A.psi_,
        A.internalCoeffs_ - B.internalCoeffs_,
        A.boundaryCoeffs_ - B.boundaryCoeffs_,
        A.source_ - B.source_
    );
}


template<class Type>
fvMatrix<Type> operator-(fvMatrix<Type>&& A, const fvMatrix<Type>& B)
{
    return std::move(A -= B);
}


template<class Type>
fvMatrix<Type> operator-(const fvMatrix<Type>& A, fvMatrix<Type>&& B)
{
    B.internalCoeffs_ = A.internalCoeffs_ - B.internalCoeffs_;
    B.boundaryCoeffs_ = A.boundaryCoeffs_ - B.boundaryCoeffs_;
    B.source_ = A.source_ - B.source_;

    return std::move(B);
}


template<class Type>
fvMatrix<Type> operator-(fvMatrix<Type>&& A, fvMatrix<Type>&& B)
{
    return std::move(A -= B);
}