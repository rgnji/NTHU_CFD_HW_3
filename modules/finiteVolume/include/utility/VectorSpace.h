#pragma once

#include "utility/Vector.h"
#include "utility/Tensor.h"
#include <cmath>
#include <concepts>
#include <array>


// Member pointers for Vector and Tensor
template<class T>
struct components {};


template<>
struct components<Vector>
{
    static constexpr std::array<double Vector::*, 2> m
    {
        &Vector::x,
        &Vector::y
    };
};


template<>
struct components<Tensor>
{
    static constexpr std::array<double Tensor::*, 4> m
    {
        &Tensor::xx,
        &Tensor::xy,
        &Tensor::yx,
        &Tensor::yy
    };
};


template<class T>
concept VectorSpace = requires
{
    components<T>::m;
};


// Free unary operators

    // Addition

        template<VectorSpace T>
        constexpr T& operator+=(T& a, const T& b)
        {
            for (auto p : components<T>::m)
                a.*p += b.*p;
            return a;
        }


        template<VectorSpace T>
        constexpr T& operator+=(T& a, double s)
        {
            for (auto p : components<T>::m)
                a.*p += s;
            return a;
        }


        template<VectorSpace T>
        constexpr T& operator+=(double s, T& a)
        {
            for (auto p : components<T>::m)
                a.*p += s;
            return a;
        }

    // Subtraction

        template<VectorSpace T>
        constexpr T& operator-=(T& a, const T& b)
        {
            for (auto p : components<T>::m)
                a.*p -= b.*p;
            return a;
        }

        template<VectorSpace T>
        constexpr T& operator-=(T& a, double s)
        {
            for (auto p : components<T>::m)
                a.*p -= s;
            return a;
        }

        template<VectorSpace T>
        constexpr T& operator-=(double s, T& a)
        {
            for (auto p : components<T>::m)
                a.*p -= s;
            return a;
        }

    // Production

        template<VectorSpace T>
        constexpr T& operator*=(T& a, double s)
        {
            for (auto p : components<T>::m)
                a.*p *= s;
            return a;
        }

    // Division

        template<VectorSpace T>
        constexpr T& operator/=(T& a, double s)
        {
            for (auto p : components<T>::m)
                a.*p /= s;
            return a;
        }


// Free binary operators

    // Addition

        template<VectorSpace T>
        constexpr T operator+(T a, const T& b)
        {
            a += b;
            return a;
        }


        template<VectorSpace T>
        constexpr T operator+(T a, double s)
        {
            a += s;
            return a;
        }

        template<VectorSpace T>
        constexpr T operator+(double s, T a)
        {
            a += s;
            return a;
        }

    // Subtraction

        template<VectorSpace T>
        constexpr T operator-(T a, const T& b)
        {
            a -= b;
            return a;
        }

        template<VectorSpace T>
        constexpr T operator-(T a, double s)
        {
            a -= s;
            return a;
        }

    // Negative

        template<VectorSpace T>
        constexpr T operator-(T a)
        {
            for (auto p : components<T>::m)
                a.*p = -(a.*p);
            return a;
        }

    // Production

        template<VectorSpace T>
        constexpr T operator*(T a, double s)
        {
            a *= s;
            return a;
        }

        template<VectorSpace T>
        constexpr T operator*(double s, T a)
        {
            a *= s;
            return a;
        }

    // Division

        template<VectorSpace T>
        constexpr T operator/(T a, double s)
        {
            a /= s;
            return a;
        }


// Specific binary operators

    //- Inner product
    constexpr double operator&(const Vector& a, const Vector& b)
    {
        double r = 0;
        for (auto p : components<Vector>::m)
            r += a.*p * b.*p;
        return r;
    }

    //- Outer product
    constexpr Tensor operator*(const Vector& a, const Vector& b)
    {
        constexpr auto V = components<Vector>::m;
        constexpr auto T = components<Tensor>::m;
        constexpr int n = 2;
        Tensor t;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                t.*T[i*n + j] = a.*V[i] * b.*V[j];
        return t;
    }

    //- T \cdot V
    constexpr Vector operator&(const Tensor& t, const Vector& v)
    {
        constexpr auto V = components<Vector>::m;
        constexpr auto T = components<Tensor>::m;
        constexpr int n = 2;
        Vector r;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                r.*V[i] += t.*T[i*n + j] * v.*V[j];
        return r;
    }


// Access components

    // For Vector and Tensor

        template<VectorSpace T>
        constexpr double& component(T& a, int i)
        {
            return a.*components<T>::m[i];
        }

        template<VectorSpace T>
        constexpr double component(const T& a, int i)
        {
            return a.*components<T>::m[i];
        }

    // For double

        constexpr double& component(double& s, int i)
        {
            return s;
        }


        constexpr double component(const double& s, int i)
        {
            return s;
        }


// Magnitude

    // For Vector and Tensor
    
        template<VectorSpace T>
        constexpr double magnitude(const T& a)
        {
            double r = 0;
            for (auto p : components<T>::m)
                r += (a.*p) * (a.*p);
            r = pow(r, 0.5);
            return r;
        }

    // For double
    
        constexpr double magnitude(const double& s)
        {
            return s;
        }


// Average

    // For Vector and Tensor

        template<VectorSpace T>
        constexpr double average(const T& a)
        {
            double r = 0;
            for (auto p : components<T>::m)
                r += a.*p;
            r /= components<T>::m.size();
            return r;
        }

    // For double

        constexpr double average(const double& s)
        {
            return s;
        }