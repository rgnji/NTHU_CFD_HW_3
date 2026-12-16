#pragma once

#include "matrix/fvMatrix.h"
#include "field/Field.h"
#include "field/volField.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"
#include "utility/Patch.h"
#include <cstddef>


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
fvMatrix<Type>::fvMatrix(fvMatrix<Type>& matrix, bool copy)
:
    psi_(matrix.psi_)
{
    if (copy)
    {
        internalCoeffs_ = matrix.internalCoeffs_;
        boundaryCoeffs_ = matrix.boundaryCoeffs_;
        source_ = matrix.source_;
    }
}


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


template<class Type>
fvMatrix<Type>& fvMatrix<Type>::negate()
{
    const std::size_t n = internalCoeffs_.size();
    for (std::size_t i = 0; i < n; i++)
    {
        internalCoeffs_[i].negate();
        boundaryCoeffs_[i].negate();
    }
    source_.negate();

    return *this;
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type>& fvMatrix<Type>::operator+=(const fvMatrix<Type> &B)
{
    lduMatrix::operator+=(B);

    const int nPatches = psi_.mesh().nPatches();
    
    for (int p = 0; p < nPatches; p++)
    {
        internalCoeffs_[p] += B.internalCoeffs_[p];
        boundaryCoeffs_[p] += B.boundaryCoeffs_[p];
    }
    source_ += B.source_;

    return *this;
}


template<class Type>
fvMatrix<Type>& fvMatrix<Type>::operator-=(const fvMatrix<Type> &B)
{
    lduMatrix::operator-=(B);

    const int nPatches = psi_.mesh().nPatches();
    
    for (int p = 0; p < nPatches; p++)
    {
        internalCoeffs_[p] -= B.internalCoeffs_[p];
        boundaryCoeffs_[p] -= B.boundaryCoeffs_[p];
    }
    source_ -= B.source_;

    return *this;
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

template<class Type>
fvMatrix<Type> operator+
(
    const fvMatrix<Type>& A,
    const fvMatrix<Type>& B
)
{
    fvMatrix<Type> C(A, false);

    C.internalCoeffs_ = lduMatrix::addNew<Field<Type>>
    (
        A.internalCoeffs_, 
        B.internalCoeffs_
    );
    C.boundaryCoeffs_ = lduMatrix::addNew<Field<Type>>
    (
        A.boundaryCoeffs_,
        B.boundaryCoeffs_
    );
    C.source_ = A.source_ + B.source_;

    return C;
}


template<class Type>
fvMatrix<Type> operator+
(
    fvMatrix<Type>&& A,
    const fvMatrix<Type>& B
)
{
    A += B;
    return std::move(A);
}


template<class Type>
fvMatrix<Type> operator+
(
    const fvMatrix<Type>& A,
    fvMatrix<Type>&& B
)
{
    B += A;
    return std::move(B);
}


template<class Type>
fvMatrix<Type> operator+
(
    fvMatrix<Type>&& A,
    fvMatrix<Type>&& B
)
{
    A += B;
    return std::move(A);
}


template<class Type>
fvMatrix<Type> operator-
(
    const fvMatrix<Type>& A,
    const fvMatrix<Type>& B
)
{
    fvMatrix<Type> C(A, false);

    C.internalCoeffs_ = lduMatrix::subNew<Field<Type>>
    (
        A.internalCoeffs_, 
        B.internalCoeffs_
    );
    C.boundaryCoeffs_ = lduMatrix::subNew<Field<Type>>
    (
        A.boundaryCoeffs_,
        B.boundaryCoeffs_
    );
    C.source_ = A.source_ - B.source_;

    return C;
}


template<class Type>
fvMatrix<Type> operator-
(
    fvMatrix<Type>&& A,
    const fvMatrix<Type>& B
)
{
    A -= B;
    return std::move(A);
}


template<class Type>
fvMatrix<Type> operator-
(
    const fvMatrix<Type>& A,
    fvMatrix<Type>&& B
)
{
    B -= A;
    return std::move(B.negate());
}


template<class Type>
fvMatrix<Type> operator-
(
    fvMatrix<Type>&& A,
    fvMatrix<Type>&& B
)
{
    A -= B;
    return std::move(A);
}