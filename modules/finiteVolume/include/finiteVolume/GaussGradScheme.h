#ifndef gradScheme_H
#define gradScheme_H


#include "field/surfaceField.h"
#include "field/volField.h"
#include "utility/pTraits.h"
#include "utility/orthoSquareMesh.h"
#include "finiteVolume/interpolation.h"


template<class Type>
class GaussGradScheme
{
// Private Member

    //- Reference of mesh
    const orthoSquareMesh& mesh_;

    //- Linear interpolation scheme
    const interpolation<Type> scheme_;


public:

    // Constructor

        //- Default constructor
        GaussGradScheme
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux
        );


    // Member Functions

        //- Calculate cell gradient
        volField<typename pTraits<Type>::ascend> calcGrad
        (
            const volField<Type>& vsf
        ) const;

        //- Calculate cell gradient from face flux
        volField<typename pTraits<Type>::ascend> gradf
        (
            const surfaceField<Type>& ssf
        ) const;
};


#include "finiteVolume/GaussGradScheme.tpp"


#endif