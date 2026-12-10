#ifndef gradScheme_H
#define gradScheme_H


#include "field/surfaceField.h"
#include "field/volField.h"


template<class Type>
class gradScheme
{
public:

    // Member Functions

        //- Calculate face values
        surfaceField<Type> calcGrad(const volField<Type>& field) const;

        //- Calculate Green-Gauss gradient
        volField<Type> gradf(const surfaceField<Type>& phi) const;
};


#endif