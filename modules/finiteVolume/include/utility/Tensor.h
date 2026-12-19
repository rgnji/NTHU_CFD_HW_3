#ifndef Tensor_H
#define Tensor_H

#include "Vector.h"


struct Tensor
{
    //- First for row, second for column
    double xx, xy, yx, yy;

    friend Tensor operator+ ( const Tensor& t1, const Tensor& t2 )
    {
        return
        {
            t1.xx + t2.xx,
            t1.xy + t2.xy,
            t1.yx + t2.yx,
            t1.yy + t2.yy
        };
    }

    friend Tensor operator+(const Tensor& t, const double& s)
    {
        return
        {
            t.xx + s,
            t.xy + s,
            t.yx + s,
            t.yy + s
        };
    }

    friend Tensor operator+(const double& s, const Tensor& t)
    {
        return
        {
            t.xx + s,
            t.xy + s,
            t.yx + s,
            t.yy + s
        };
    }

    friend Tensor operator- ( const Tensor& t1, const Tensor& t2 )
    {
        return
        {
            t1.xx - t2.xx,
            t1.xy - t2.xy,
            t1.yx - t2.yx,
            t1.yy - t2.yy
        };
    }

    // Scaling
    friend Tensor operator* ( const double& s, const Tensor& t )
    {
        return
        {
            s * t.xx,
            s * t.xy,
            s * t.yx,
            s* t.yy
        };
    }
    friend Tensor operator* ( const Tensor& t, const double& s )
    {
        return
        {
            s * t.xx,
            s * t.xy,
            s * t.yx,
            s* t.yy
        };
    }

    friend Tensor operator/ ( const Tensor& t, const double& s )
    {
        return
        {
            t.xx / s,
            t.xy / s,
            t.yx / s,
            t.yy / s
        };
    }

    // Outer product
    friend Tensor operator* ( const Vector& v1, const Vector& v2 )
    {
        return
        {
            v1.x * v2.x,
            v1.x * v2.y,
            v1.y * v2.x,
            v1.y * v2.y
        };
    }

    // Vector tensor dot product
    friend Vector operator& ( const Vector& v, const Tensor& t )
    {
        return 
        {
            v.x * t.xx + v.y * t.yx,
            v.x * t.xy + v.y * t.yy
        };
    }
    friend Vector operator& ( const Tensor& t, const Vector& v )
    {
        return
        {
            t.xx * v.x + t.xy * v.y,
            t.yx * v.x + t.yy * v.y
        };
    }
};

#endif