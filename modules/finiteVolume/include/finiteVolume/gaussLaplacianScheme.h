#ifndef gaussLaplacianScheme_H
#define gaussLaplacianScheme_H


#include "field/surfaceField.h"
#include "field/volField.h"
#include "utility/orthoSquareMesh.h"
#include "matrix/fvMatrix.h"


class Dictionary;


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
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux,
            const Dictionary& dict
        );


    // Member Functions

        //- Implicit laplacian
        fvMatrix<Type> fvmLaplacian
        (
            const surfaceField<Type>& phi,
            const volField<Type>& psi
        );
};


#include "finiteVolume/gaussLaplacianScheme.tpp"


#endif