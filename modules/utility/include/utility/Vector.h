#ifndef Vector_H
#define Vector_H


struct Vector
{
    double x,y;
    

    friend Vector operator+
    (
        const Vector& v1,
        const Vector& v2
    )
    {
        return {v1.x + v2.x, v1.y + v2.y};
    }

    friend Vector operator-
    (
        const Vector& v1,
        const Vector& v2
    )
    {
        return {v1.x - v2.x, v1.y - v2.y};
    }

    // Scaling
    friend Vector operator*
    (
        const Vector& v,
        const double& s
    )
    {
        return {v.x * s, v.y * s};
    }
    friend Vector operator*
    (
        const double& s,
        const Vector& v
    )
    {
        return {v.x * s, v.y * s};
    }

    friend Vector operator/
    (
        const Vector& v,
        const double& s
    )
    {
        return {v.x / s, v.y / s};
    }

    // Dot product
    friend double operator&
    (
        const Vector& v1,
        const Vector& v2
    )
    {
        return v1.x * v2.x + v1.y * v2.y;
    }
};


#endif