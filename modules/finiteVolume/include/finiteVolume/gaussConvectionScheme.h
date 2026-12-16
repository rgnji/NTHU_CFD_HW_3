#ifndef gaussConvectionScheme_H
#define gaussConvectionScheme_H

#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"
#include "finiteVolume/interpolation.h"


template<class Type>
class gaussConvectionScheme
{
    // Private Member

        //- Mesh
        const orthoSquareMesh& mesh_;

        //- Interpolation scheme
        const interpolation<Type> scheme_;


public:

    // Constructor

        //- Construct from mesh
        gaussConvectionScheme
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux,
            const Dictionary& dict
        );


    // Member Functions

        //- Implicit divergence
        fvMatrix<Type> fvmDiv
        (
            const surfaceField<Type>& phi,
            const volField<Type>& psi
        );
};


#include "finiteVolume/gaussConvectionScheme.tpp"


#endif