#pragma once

#include "utility/Vector.h"
#include "utility/Tensor.h"


template<class A, class B> struct outerProduct;

template<> struct outerProduct<double, double>
{
    using type = double;
};

template<> struct outerProduct<double, Vector>
{
    using type = Vector;
};

template<> struct outerProduct<Vector, Vector>
{
    using type = Tensor;
};
