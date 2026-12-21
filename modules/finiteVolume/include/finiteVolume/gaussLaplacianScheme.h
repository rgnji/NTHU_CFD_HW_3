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

        //- Face flux
        const surfaceField<double>& phi_;


public:

    // Constructor

        //- Construct from field and mesh
        gaussLaplacianScheme
        (
            const orthoSquareMesh& mesh,
            const surfaceField<double>& phi
        );


    // Member Functions

        //- Implicit laplacian
        fvMatrix<Type> fvmLaplacian
        (
            volField<Type>& psi
        );

        //- Implicity laplacian
        fvMatrix<Type> fvmLaplacian
        (
            volField<Type>&& psi
        ) = delete;
};


#include "finiteVolume/gaussLaplacianScheme.tpp"


#endif