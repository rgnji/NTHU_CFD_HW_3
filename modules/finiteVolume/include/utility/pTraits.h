#ifndef pTraits_H
#define pTraits_H

#include "Tensor.h"
#include "utility/Vector.h"
#include "utility/Tensor.h"
#include <array>
#include <string_view>


template<class Type> struct pTraits;

template<> struct pTraits<double>
{
    static constexpr double zero = 0.0;
    static constexpr double one = 1.0;
    static constexpr int nComponents = 1;
    static constexpr int rank = 0;
    static constexpr std::string_view typeName = "double";
    static constexpr std::array<std::string_view, nComponents> 
        componentNames = {""};
    using cmptType = double;
    using ascend = Vector;
};

template<> struct pTraits<Vector>
{
    static constexpr Vector zero{0.0, 0.0};
    static constexpr Vector one{1.0, 1.0};
    static constexpr int nComponents = 2;
    static constexpr int rank = 1;
    static constexpr std::string_view typeName = "vector";
    static constexpr std::array<std::string_view, nComponents> 
        componentNames = {"x", "y"};
    using cmptType = double;
    using ascend = Tensor;
};

template<> struct pTraits<Tensor>
{
    static constexpr Tensor zero{0.0, 0.0, 0.0, 0.0};
    static constexpr Tensor one{1.0, 1.0, 1.0, 1.0};
    static constexpr int nComponents = 4;
    static constexpr int rank = 2;
    static constexpr std::string_view typeName = "tensor";
    static constexpr std::array<std::string_view, nComponents> 
        componentNames = {"xx", "xy", "yx", "yy"};
    using cmptType = double;
};


#endif