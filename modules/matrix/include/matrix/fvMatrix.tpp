#pragma once

#include "fvMatrix.h"
#include "field/Field.h"
#include "field/volField.h"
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
void fvMatrix<Type>::buildInternalCoeffs(int patch, int face, Type coeff)
{
    internalCoeffs_[patch][face] += coeff;
}


template<class Type>
void fvMatrix<Type>::buildBoundaryCoeffs(int patch, int face, Type coeff)
{
    boundaryCoeffs_[patch][face] += coeff;
}


template<class Type>
void fvMatrix<Type>::addSource(int cell, const Type &value)
{
    source_.set(cell, source_.get(cell) + value);
}


template<class Type>
void fvMatrix<Type>::clearSource()
{
    for (int k=0; k<source_.size(); k++)
                source_.set(k, pTraits<Type>::zero);
}


template<class Type>
fvMatrix<Type> fvMatrix<Type>::correct()
{
    fvMatrix copy(*this);

    for (int p = 0; p < internalCoeffs_.size(); p++)
    {
        const Patch& patch = psi_.mesh().patch(p);

        for (int f = 0; f < internalCoeffs_[p].size(); f++)
        {
            int owner = patch.faceCells(f);

            copy.source_[owner] += boundaryCoeffs_[p][f];
            copy.buildDiag(owner, internalCoeffs_[p][f]);
        }
    }

    return copy;
}


template<class Type>
const std::vector<double>& fvMatrix<Type>::component(int n) const
{
    
}