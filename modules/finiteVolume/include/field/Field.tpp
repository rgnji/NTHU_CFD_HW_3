#pragma once

#include "field/Field.h"
#include "utility/pTraits.h"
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
Field<Type>::Field(const Field<Type>& field)
:
    N_(field.N_),
    field_(field.field_)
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
Field<Type> Field<Type>::component(int n)
{
    std::vector<Type> result;
    for (int i = 0; i < N_; i++)
    {
        result.push_back(pTraits<Type>::component(field_[i], n));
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
    const Type* __restrict__ pfield = field.field_.data();
    Type* __restrict__ pthis = field_.data();

    for (int i = 0; i < n; i++)
        pthis[i] += pfield[i];

    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator-=(const Field<Type> &field)
{
    const std::size_t n = field.size();
    const Type* __restrict__ pfield = field.field_.data();
    Type* __restrict__ pthis = field_.data();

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
Field<Type>& Field<Type>::operator*=(const Field<double>& s)
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        s.field_.begin(),
        field_.begin(),
        [](Type x, double y)
        {
            return x * y;
        }
    );
    return *this;
}


template<class Type>
Field<Type>& Field<Type>::operator/=(const Field<double>& field)
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        field.field_.begin(),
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
        std::back_inserter(field_),
        [](Type x)
        {
            return x * -1;
        }
    );
    
    return std::move(*this);
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

template<class Type>
Field<Type> operator*(const double& s, const Field<Type>& field)
{
    std::vector<Type> result;
    result.reserve(field.size());

    const std::vector<Type>& src = field.field_;

    std::transform
    (
        src.begin(), 
        src.end(), 
        std::back_inserter(result),
        [s](Type x)
        {
            return x * s;
        }
    );

    return Field<Type>(result);
}


template<class Type>
Field<Type> operator*(const Field<Type>& field, const double& s)
{
    return s * field;
}


template<class Type>
Field<Type> operator*(Field<Type> A, const Field<double>& B)
{
    std::transform
    (
        A.field_.begin(),
        A.field_.end(),
        B.field_.begin(),
        A.field_.begin(),
        [](Type a, double b)
        {
            return a * b;
        }
    );
    return std::move(A);
}


template<class Type>
Field<Type> operator/(const Field<Type>& field, const double& s)
{
    std::vector<Type> result;
    result.reserve(field.size());
    
    const std::vector<Type>& src = field.field_;

    std::transform
    (
        src.begin(), 
        src.end(), 
        std::back_inserter(result),
        [s](Type x)
        {
            return x / s;
        }
    );

    return Field<Type>(result);
}


template<class Type>
Field<Type> operator/(const double& s, const Field<Type>& field)
{
    std::vector<Type> result;
    result.reserve(field.size());
    
    const std::vector<Type>& src = field.field_;

    std::transform
    (
        src.begin(), 
        src.end(), 
        std::back_inserter(result),
        [s](Type x)
        {
            return s / x;
        }
    );

    return Field<Type>(result);
}


template<class Type>
Field<Type> operator+(Field<Type> A, const Field<Type>& B)
{
    A += B;
    return std::move(A);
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
    return std::move(A);
}


template<class Type>
Field<Type> operator-(const Field<Type>& A, Field<Type>&& B)
{
    B.negate();
    B += A;
    return std::move(B);
}