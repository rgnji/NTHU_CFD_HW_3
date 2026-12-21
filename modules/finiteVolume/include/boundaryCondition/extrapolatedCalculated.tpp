#pragma once

#include "boundaryCondition/extrapolatedCalculated.h"
#include <stdexcept>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
extrapolatedCalculated<Type>::extrapolatedCalculated
(
    const volField<Type>& vf,
    const Patch& patch,
    const Dictionary dict
)
:
    PatchField<Type>(vf, patch, dict)
{}


template<class Type>
extrapolatedCalculated<Type>::extrapolatedCalculated
(
    const extrapolatedCalculated<Type>& pf,
    const volField<Type>& vf
)
:
    PatchField<Type>(pf, vf)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
std::unique_ptr<PatchField<Type>> 
extrapolatedCalculated<Type>::clone(const volField<Type>& vf) const
{
    return std::make_unique<extrapolatedCalculated<Type>>(*this, vf);
}


template<class Type>
void extrapolatedCalculated<Type>::evaluate()
{
    const Patch& patch = this->patch();
    for (int f = 0; f < patch.nFaces(); f++)
    {
        int owner = patch.faceCells(f);
        this->fieldList()[f] = this->psi()[owner];
    }
}


template<class Type>
Field<Type> extrapolatedCalculated<Type>::valueInternalCoeffs() const
{
    throw std::runtime_error
    (
        "valueInternalCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}


template<class Type>
Field<Type> extrapolatedCalculated<Type>::valueBoundaryCoeffs() const
{
    throw std::runtime_error
    (
        "valueBoundaryCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}


template<class Type>
Field<Type> extrapolatedCalculated<Type>::gradientInternalCoeffs() const
{
    throw std::runtime_error
    (
        "gradientInternalCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}


template<class Type>
Field<Type> extrapolatedCalculated<Type>::gradientBoundaryCoeffs() const
{
    throw std::runtime_error
    (
        "gradientBoundaryCoeffs() cannot be called for a calculated patch ("
      + this->patch().name() + " of " + this->psi().name()
      + "). Implicitly solved fields need a real boundary condition."
    );
}