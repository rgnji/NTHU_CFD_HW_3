#pragma once

#include "boundaryCondition/fixedValue.h"
#include "utility/Dictionary.h"
#include "utility/pTraits.h"
#include "utility/Patch.h"
#include "field/volField.h"


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
fixedValue<Type>::fixedValue
(
    const volField<Type>& vf,
    const Patch& patch,
    const Dictionary dict
)
:
    PatchField<Type>(vf, patch, dict)
{
    for (int k=0; k<this->size(); k++)
    {
        this->set(k, dict.get<Type>("value"));
    }
}


template<class Type>
fixedValue<Type>::fixedValue
(
    const fixedValue<Type>& pf,
    const volField<Type>& vf
)
:
    PatchField<Type>(pf, vf)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
std::unique_ptr<PatchField<Type>> fixedValue<Type>::clone
(
    const volField<Type>& vf
) const
{
    return std::make_unique<fixedValue<Type>>(*this, vf);
}


template<class Type>
Field<Type> fixedValue<Type>::valueInternalCoeffs() const
{
    return Field<Type>(this->size(), pTraits<Type>::zero);
}


template<class Type>
Field<Type> fixedValue<Type>::valueBoundaryCoeffs() const
{
    return *this;
}


template<class Type>
Field<Type> fixedValue<Type>::gradientInternalCoeffs() const
{
    Field<Type> field(this->size());
    const auto& deltaCoeffs = this->patch().deltaCoeffs();

    for (int k=0; k<this->size(); k++)
    {
        field.set(k, pTraits<Type>::one * deltaCoeffs[k] * -1);
    }

    return field;
}


template<class Type>
Field<Type> fixedValue<Type>::gradientBoundaryCoeffs() const
{
    Field<Type> field(this->size());
    const auto& deltaCoeffs = this->patch().deltaCoeffs();

    for (int k=0; k<this->size(); k++)
    {
        field.set(k, this->get(k) * deltaCoeffs[k]);
    }

    return field;
}