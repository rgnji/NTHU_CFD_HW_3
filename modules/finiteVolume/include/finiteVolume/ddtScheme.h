#ifndef ddtScheme_H
#define ddtScheme_H

#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include "utility/orthoSquareMesh.h"


template<class Type>
class ddtScheme
{
    // Private

        //- Mesh
        const orthoSquareMesh& mesh_;


public:

    // Construct

        //- Construct from mesh
        ddtScheme(const orthoSquareMesh& mesh);
        

    // Member Function

        //- Euler backward
        fvMatrix<Type> fvmDdt(const volField<Type>& psi);
};


#include "finiteVolume/ddtScheme.tpp"


#endif