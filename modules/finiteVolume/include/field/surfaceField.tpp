#pragma once

#include "field/Field.h"
#include "field/surfaceField.h"


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
surfaceField<Type>::surfaceField(const orthoSquareMesh& mesh)
:
    Field<Type>(mesh.nFaces()),
    mesh_(mesh)
{}


template<class Type>
surfaceField<Type>::surfaceField
(
    const orthoSquareMesh& mesh,
    Type value
)
:
    Field<Type>(mesh.nFaces(), value),
    mesh_(mesh)
{}


template<class Type>
surfaceField<Type>::surfaceField
(
    const orthoSquareMesh& mesh,
    const std::vector<Type>& field
)
:
    Field<Type>(field),
    mesh_(mesh)
{}


template<class Type>
surfaceField<Type>::surfaceField
(
    const orthoSquareMesh& mesh,
    const Field<Type>& field
)
:
    Field<Type>(field),
    mesh_(mesh)
{}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
Type& surfaceField<Type>::operator[](const int& a)
{
    return Field<Type>::operator[](a);
}


template<class Type>
const Type& surfaceField<Type>::operator[](const int& a) const
{
    return Field<Type>::operator[](a);
}