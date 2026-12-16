#pragma once

#include "matrix/fvMatrix.h"
#include "field/Field.h"
#include "field/volField.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"
#include "utility/Patch.h"


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type>::fvMatrix(volField<Type>& psi)
:
    lduMatrix(psi.mesh()),
    psi_(psi),
    source_(psi.mesh().nCells(), pTraits<Type>::one * 0)
{
    for (int p=0; p<psi.boundary().size(); p++)
    {
        const auto& patch = *(psi.boundary().at(p));
        Field<Type> zero(patch.patch().nFaces(), pTraits<Type>::zero);

        internalCoeffs_.push_back(zero);
        boundaryCoeffs_.push_back(zero);
    }
}


template<class Type>
fvMatrix<Type>::fvMatrix(fvMatrix<Type>& matrix)
:
    psi_(matrix.psi_),
    internalCoeffs_(matrix.internalCoeffs_),
    boundaryCoeffs_(matrix.boundaryCoeffs_),
    source_(matrix.source_)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
void fvMatrix<Type>::clearSource()
{
    for (int k=0; k<source_.size(); k++)
        source_.set(k, pTraits<Type>::zero);
}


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


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type>& fvMatrix<Type>::operator+=(const fvMatrix<Type> &B)
{
    
}