#ifndef Tensor_H
#define Tensor_H


struct Tensor
{
    // Member (first for row, second for column)
    
        double xx = 0;
        double xy = 0;
        double yx = 0;
        double yy = 0;
};


#include "utility/VectorSpace.h"


#endif