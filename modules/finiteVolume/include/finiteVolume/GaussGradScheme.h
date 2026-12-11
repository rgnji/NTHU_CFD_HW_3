#ifndef gradScheme_H
#define gradScheme_H


#include "field/surfaceField.h"
#include "field/volField.h"
#include "interpolation/interpolation.h"
#include <memory>


template<class Type>
class GaussGradScheme
{
// Private Member

    //- Linear interpolation scheme
    const interpolation<Type> scheme_;


public:

    // Constructor

        //- Default constructor
        GaussGradScheme();


    // Member Functions

        //- Calculate cell gradient
        volField<Type> calcGrad(const volField<Type>& field) const;

        //- Calculate face gradient
        surfaceField<Type> gradf(const volField<Type>& field) const;
};


#endif