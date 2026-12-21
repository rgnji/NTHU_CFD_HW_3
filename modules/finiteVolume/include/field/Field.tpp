#pragma once

#include "field/Field.h"
#include "utility/VectorSpace.h"
#include <algorithm>
#include <functional>
#include <iterator>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
Field<Type>::Field(const std::vector<Type>& field)
:
    N_(field.size()),
    field_(field)
{}


template<class Type>
Field<Type>::Field(int size, const Type& value)
:
    N_(size),
    field_(size, value)
{}


template<class Type>
Field<Type>::Field()
:
    N_(0)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
void Field<Type>::set(int N, Type value)
{
    field_[N] = value;
}


template<class Type>
Type Field<Type>::get(int N) const
{
    return field_[N];
}


template<class Type>
void Field<Type>::resize(int size)
{
    N_ = size;
    field_.resize(size);
}


template<class Type>
void Field<Type>::push_back(Type value)
{
    N_ += 1;
    field_.push_back(value);
}


template<class Type>
Field<double> Field<Type>::component(int n) const
{
    Field<double> result;
    for (int i = 0; i < N_; i++)
    {
        result.push_back(::component(field_[i], n));
    }
    return result;
}


template<class Type>
void Field<Type>::negate()
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        field_.begin(),
        std::negate<>{}
    );
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
Type& Field<Type>::operator[](const int &a)
{
    return field_.at(a);
}


template<class Type>
const Type& Field<Type>::operator[](const int &a) const
{
    return field_.at(a);
}


template<class Type>
Field<Type>& Field<Type>::operator+=(const Field<Type> &field)
{
    const std::size_t n = field.size();
    const Type* pfield = field.field_.data();
    Type* pthis = field_.data();

    for (int i = 0; i < n; i++)
        pthis[i] += pfield[i];

    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator-=(const Field<Type> &field)
{
    const std::size_t n = field.size();
    const Type* pfield = field.field_.data();
    Type* pthis = field_.data();

    for (int i = 0; i < n; i++)
        pthis[i] -= pfield[i];

    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator*=(const double s)
{
    for (Type& x : field_)
        x *= s;
    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator*=(const Field<double>& field)
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        field.field().begin(),
        field_.begin(),
        [](Type x, double y)
        {
            return x * y;
        }
    );
    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator/=(const double s)
{
    for (Type& x : field_)
        x /= s;
    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator/=(const Field<double>& field)
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        field.field().begin(),
        field_.begin(),
        [](Type a, double b)
        {
            return a / b;
        }
    );
    return *this;
}


template<class Type>
Field<Type> Field<Type>::operator-() const &
{
    std::vector<Type> result;
    result.reserve(this->size());

    std::transform
    (
        field_.begin(),
        field_.end(),
        std::back_inserter(result),
        [](Type x)
        {
            return x * -1;
        }
    );

    return Field<Type>(result);
}


template<class Type>
Field<Type> Field<Type>::operator-() &&
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        field_.begin(),
        [](Type x)
        {
            return x * -1;
        }
    );
    
    return std::move(*this);
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

template<class Type>
Field<Type> operator+(Field<Type> A, const Field<Type>& B)
{
    A += B;
    return A;
}


template<class Type>
Field<Type> operator+(const Field<Type>& A, Field<Type>&& B)
{
    B += A;
    return std::move(B);
}


template<class Type>
Field<Type> operator-(Field<Type> A, const Field<Type>& B)
{
    A -= B;
    return A;
}


template<class Type>
Field<Type> operator-(const Field<Type>& A, Field<Type>&& B)
{
    B.negate();
    B += A;
    return std::move(B);
}


template<class Type>
Field<Type> operator*(Field<Type> field, const double& s)
{
    std::transform
    (
        field.field().begin(),
        field.field().end(),
        field.fieldList().begin(),
        [s](Type a)
        {
            return a * s;
        }
    );
    return field;
}


template<class Type>
Field<Type> operator*(const double& s, Field<Type> field)
{
    std::transform
    (
        field.field().begin(),
        field.field().end(),
        field.fieldList().begin(),
        [s](Type a)
        {
            return a * s;
        }
    );
    return field;
}


template<class Type>
Field<Type> operator*(Field<Type> A, const Field<double>& B)
{
    std::transform
    (
        A.field().begin(),
        A.field().end(),
        B.field().begin(),
        A.fieldList().begin(),
        [](Type a, double b)
        {
            return a * b;
        }
    );
    return A;
}


template<class Type>
Field<Type> operator*(const Field<double>& B, Field<Type> A)
{
    std::transform
    (
        A.field().begin(),
        A.field().end(),
        B.field().begin(),
        A.fieldList().begin(),
        [](Type a, double b)
        {
            return a * b;
        }
    );
    return A;
}


template<class Type>
Field<Type> operator/(Field<Type> field, const double& s)
{
    std::transform
    (
        field.field().begin(), 
        field.field().end(), 
        field.fieldList().begin(),
        [s](Type x)
        {
            return x / s;
        }
    );

    return field;
}


template<class Type>
Field<Type> operator/(const double& s, Field<Type> field)
{
    std::transform
    (
        field.field().begin(), 
        field.field().end(), 
        field.fieldList().begin(),
        [s](Type x)
        {
            return s / x;
        }
    );

    return field;
}


inline Field<Tensor> operator*(const Field<Vector>& A, const Field<Vector>& B)
{
    Field<Tensor> C;
    C.fieldList().reserve(A.size());

    std::transform
    (
        A.field().begin(),
        A.field().end(),
        B.field().begin(),
        C.fieldList().begin(),
        [](Vector a, Vector b)
        {
            return a * b;
        }
    );
    return C;
}