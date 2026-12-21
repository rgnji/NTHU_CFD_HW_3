#pragma once

#include "boundaryCondition/calculated.h"
#include <stdexcept>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
calculated<Type>::calculated
(
    const volField<Type>& vf,
    const Patch& patch,
    const Dictionary dict
)
:
    PatchField<Type>(vf, patch, dict)
{}


template<class Type>
calculated<Type>::calculated
(
    const calculated<Type>& pf,
    const volField<Type>& vf
)
:
    PatchField<Type>(pf, vf)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
std::unique_ptr<PatchField<Type>> 
calculated<Type>::clone(const volField<Type>& vf) const
{
    return std::make_unique<calculated<Type>>(*this, vf);
}


template<class Type>
Field<Type> calculated<Type>::valueInternalCoeffs() const
{
    throw std::runtime_error
    (
        "valueInternalCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}


template<class Type>
Field<Type> calculated<Type>::valueBoundaryCoeffs() const
{
    throw std::runtime_error
    (
        "valueBoundaryCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}


template<class Type>
Field<Type> calculated<Type>::gradientInternalCoeffs() const
{
    throw std::runtime_error
    (
        "gradientInternalCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}


template<class Type>
Field<Type> calculated<Type>::gradientBoundaryCoeffs() const
{
    throw std::runtime_error
    (
        "gradientBoundaryCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}