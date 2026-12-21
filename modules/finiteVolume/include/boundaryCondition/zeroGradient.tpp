#pragma once

#include "boundaryCondition/zeroGradient.h"
#include "utility/pTraits.h"


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
zeroGradient<Type>::zeroGradient
(
    const volField<Type>& vf,
    const Patch& patch,
    const Dictionary dict
)
:
    PatchField<Type>(vf, patch, dict)
{
    auto faceCells = patch.faceCells();

    for (int k=0; k<this->size(); k++)
    {
        this->set(k, vf.get(faceCells[k]));
    }
}


template<class Type>
zeroGradient<Type>::zeroGradient
(
    const zeroGradient<Type>& pf,
    const volField<Type>& vf
)
:
    PatchField<Type>(pf, vf)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
std::unique_ptr<PatchField<Type>> zeroGradient<Type>::clone
(
    const volField<Type>& vf
) const
{
    return std::make_unique<zeroGradient<Type>>(*this, vf);
}


template<class Type>
void zeroGradient<Type>::evaluate()
{
    const auto& faceCells = this->patch().faceCells();

    for (int k=0; k<this->size(); k++)
    {
        this->set(k, this->psi().get(faceCells[k]));
    }
}


template<class Type>
Field<Type> zeroGradient<Type>::snGrad() const
{
    return Field<Type>(this->size(), pTraits<Type>::zero);
}


template<class Type>
Field<Type> zeroGradient<Type>::valueInternalCoeffs() const
{
    return Field<Type>(this->size(), pTraits<Type>::one);
}


template<class Type>
Field<Type> zeroGradient<Type>::valueBoundaryCoeffs() const
{
    return Field<Type>(this->size(), pTraits<Type>::zero);
}


template<class Type>
Field<Type> zeroGradient<Type>::gradientInternalCoeffs() const
{
    return Field<Type>(this->size(), pTraits<Type>::zero);
}


template<class Type>
Field<Type> zeroGradient<Type>::gradientBoundaryCoeffs() const
{
    return Field<Type>(this->size(), pTraits<Type>::zero);
}