#pragma once

#include "field/Field.h"
#include "field/PatchField.h"
#include "utility/Patch.h"
#include "field/volField.h"
#include "utility/Dictionary.h"


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
PatchField<Type>::PatchField
(
    const volField<Type>& vf,
    const Patch& patch,
    const Dictionary dict
)
:
    Field<Type>(patch.nFaces()),
    psi_(vf),
    patch_(patch)
{}


template<class Type>
PatchField<Type>::PatchField
(
    const PatchField& pf,
    const volField<Type>& vf
)
:
    Field<Type>(pf.field()),
    psi_(vf),
    patch_(pf.patch_)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
Field<Type> PatchField<Type>::patchInternalField() const
{
    Field<Type> field(this->size());
    auto owner = patch_.faceCells();

    for 
    (int k=0; k<owner.size(); k++)
    {
        field.set(k, psi_.get(owner[k]));
    }

    return field;
}


template<class Type>
Field<Type> PatchField<Type>::snGrad() const
{
    Field<Type> field(this->size());
    const auto& deltaCoeffs = this->patch().deltaCoeffs();
    auto faceCells = patch_.faceCells();

    for (int k=0; k<this->size(); k++)
    {

        field.set
        (
            k, 
            (this->get(k) - this->psi().get(faceCells[k])) * deltaCoeffs[k]
        );
    }

    return field;
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
PatchField<Type>& PatchField<Type>::operator=(const PatchField<Type>& pf)
{
    Field<Type>::operator=(pf);
    return *this;
}


template<class Type>
PatchField<Type>& PatchField<Type>::operator=(const Field<Type>& f)
{
    Field<Type>::operator=(f);
    return *this;
}