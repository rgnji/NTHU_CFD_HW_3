#pragma once

#include "field/Field.h"
#include "field/surfaceField.h"
#include <algorithm>
#include <utility>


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


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator=(const surfaceField& sf)
{
    if (this == &sf) return *this;
    Field<Type>::operator=(sf);
    return *this;
}

template<class Type>
surfaceField<Type>& surfaceField<Type>::operator=(surfaceField&& sf) noexcept
{
    Field<Type>::operator=(std::move(sf));
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator+=(const surfaceField<Type>& A)
{
    std::transform
    (
        this->field().begin(),
        this->field().end(),
        A.field().begin(),
        this->fieldList().begin(),
        [](Type a, Type b)
        {
            return a + b;
        }
    );
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator-=(const surfaceField<Type>& A)
{
    std::transform
    (
        this->field().begin(),
        this->field().end(),
        A.field().begin(),
        this->fieldList().begin(),
        [](Type a, Type b)
        {
            return a - b;
        }
    );
    return *this;
}


template<class Type>
surfaceField<Type> surfaceField<Type>::operator-() const &
{
    surfaceField<Type> res(*this);
    std::transform
    (
        this->field().begin(),
        this->field().end(),
        res.fieldList().begin(),
        [](Type a)
        {
            return - a;
        }
    );
    return res;
}


// * * * * * * * * * * * * * *  Free operators * * * * * * * * * * * * * * * //

template<class Type>
surfaceField<Type> operator+
(
    surfaceField<Type> A, 
    const surfaceField<Type>& B
)
{
    A += B;
    return A;
}


template<class Type>
surfaceField<Type> operator+
(
    const surfaceField<Type>& A, 
    surfaceField<Type>&& B
)
{
    B += A;
    return std::move(B);
}


template<class Type>
surfaceField<Type> operator-
(
    surfaceField<Type> A, 
    const surfaceField<Type>& B
)
{
    A -= B;
    return A;
}


template<class Type>
surfaceField<Type> operator-
(
    const surfaceField<Type>& A, 
    surfaceField<Type>&& B
)
{
    B.negate();
    B += A;
    return std::move(B);
}