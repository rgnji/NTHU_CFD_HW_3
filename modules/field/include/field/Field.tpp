#pragma once

#include "field/Field.h"
#include <functional>
#include <algorithm>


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


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
int Field<Type>::size() const
{
    return N_;
}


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
Field<Type>& Field<Type>::negate()
{
    std::transform
    (
        field_.begin(),
        field_.end(),
        field_.begin(),
        std::negate<Type>{}
    );
    return *this;
}