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
    Field<Type>::operator+=(A);
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator-=(const surfaceField<Type>& A)
{
    Field<Type>::operator-=(A);
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator*=
(
    const double& s
)
{
    Field<Type>::operator*=(s);
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator*=
(
    const surfaceField<double>& s
)
{
    Field<Type>::operator*=(s);
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator/=
(
    const double& s
)
{
    Field<Type>::operator/=(s);
    return *this;
}


template<class Type>
surfaceField<Type>& surfaceField<Type>::operator/=
(
    const surfaceField<double>& s
)
{
    Field<Type>::operator/=(s);
    return *this;
}


template<class Type>
surfaceField<Type> surfaceField<Type>::operator-() const &
{
    surfaceField<Type> res(*this);
    res.negate();
    return res;
}


template<class Type>
surfaceField<Type> surfaceField<Type>::operator-() &&
{
    this->negate();
    return std::move(*this);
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


template<class Type>
surfaceField<Type> operator*
(
    surfaceField<Type> A,
    double s
)
{
    A *= s;
    return A;
}


template<class Type>
surfaceField<Type> operator*
(
    double s,
    surfaceField<Type> A
)
{
    A *= s;
    return A;
}


template<class Type>
requires (!std::is_same_v<Type, double>)
surfaceField<Type> operator*
(
    surfaceField<Type> A,
    const surfaceField<double>& B
)
{
    A *= B;
    return A;
}


template<class Type>
surfaceField<Type> operator*
(
    const surfaceField<double>& B,
    surfaceField<Type> A
)
{
    A *= B;
    return A;
}


template<class Type>
surfaceField<Type> operator/
(
    surfaceField<Type> A,
    double s
)
{
    A /= s;
    return A;
}


template<class Type>
surfaceField<Type> operator/
(
    surfaceField<Type> A,
    const surfaceField<double>& s
)
{
    A /= s;
    return A;
}