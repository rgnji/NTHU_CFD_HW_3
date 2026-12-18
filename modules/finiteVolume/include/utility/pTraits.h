#ifndef pTraits_H
#define pTraits_H

#include "utility/Vector.h"
#include "utility/Tensor.h"
#include <stdexcept>
#include <vector>


template<class Type> struct pTraits;

template<> struct pTraits<double>
{
    static constexpr double zero = 0.0;
    static constexpr double one = 1.0;
    static constexpr int nComponents = 1;
    using ascend = Vector;

    static double& component(double& value, int n)
    {
        return value;
    }
    static std::string compStr(int n)
    {
        return "";
    }
};

template<> struct pTraits<Vector>
{
    static constexpr Vector zero{0.0, 0.0};
    static constexpr Vector one{1.0, 1.0};
    static constexpr int nComponents = 2;
    using ascend = Tensor;

    static double& component(Vector& value, int n)
    {
        if (n > 1) 
            throw std::runtime_error("Vector component index out of range");
    
        static constexpr double Vector::* member[2] =
        {
            &Vector::x,
            &Vector::y
        };

        return value.*member[n];
    }
    static std::string compStr(int n)
    {
        if (n > 1) 
            throw std::runtime_error("Vector component index out of range");

        std::vector<std::string> words{"x", "y"};
        return words[n];
    }
};

template<> struct pTraits<Tensor>
{
    static constexpr Tensor zero{0.0, 0.0, 0.0, 0.0};
    static constexpr Tensor one{1.0, 1.0, 1.0, 1.0};
    static constexpr int nComponents = 4;
    using ascend = Tensor;

    static double& component(Tensor& value, int n)
    {
        if (n > 3) 
            throw std::runtime_error("Tensor component index out of range");

        static constexpr double Tensor::* member[4] =
        {
            &Tensor::xx,
            &Tensor::xy,
            &Tensor::yx,
            &Tensor::yy
        };

        return value.*member[n];
    }
    static std::string compStr(int n)
    {
        if (n > 3) 
            throw std::runtime_error("Tensor component index out of range");

        std::vector<std::string> words{"xx", "xy", "yx", "yy"};
        return words[n];
    }
};


#endif