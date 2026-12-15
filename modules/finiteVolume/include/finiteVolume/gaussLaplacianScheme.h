#ifndef gaussLaplacianScheme_H
#define gaussLaplacianScheme_H


#include "field/surfaceField.h"
#include "field/volField.h"
#include "utility/orthoSquareMesh.h"
#include "matrix/fvMatrix.h"


template<class Type>
class gaussLaplacianScheme
{
    // Private Member

        //- Mesh
        const orthoSquareMesh& mesh_;


public:

    // Constructor

        //- Construct from field and mesh
        gaussLaplacianScheme
        (
            const orthoSquareMesh& mesh
        );


    // Member Functions

        //- Calculate coefficients
        fvMatrix<Type> fvmLaplacian
        (
            const surfaceField<Type>& phi,
            const volField<Type>& psi
        );
};


#include "finiteVolume/gaussLaplacianScheme.tpp"


#endif