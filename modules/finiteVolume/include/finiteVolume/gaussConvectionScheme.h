#ifndef gaussConvectionScheme_H
#define gaussConvectionScheme_H

#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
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

        //- Face flux
        const surfaceField<double>& phi_;


public:

    // Constructor

        //- Construct from mesh
        gaussConvectionScheme
        (
            const orthoSquareMesh& mesh,
            const surfaceField<double>& phi
        );


    // Member Functions

        //- Implicit divergence
        fvMatrix<Type> fvmDiv
        (
            const volField<Type>& psi
        );

        //- Explicit divergence
        volField<Type> fvcDiv();
};


#include "finiteVolume/gaussConvectionScheme.tpp"


#endif