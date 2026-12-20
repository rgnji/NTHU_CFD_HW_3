#pragma once

#include "finiteVolume/ddtScheme.h"


template<class Type>
ddtScheme<Type>::ddtScheme(const orthoSquareMesh& mesh)
:
    mesh_(mesh)
{}


template<class Type>
fvMatrix<Type> ddtScheme<Type>::fvmDdt(const volField<Type> &psi)
{
    fvMatrix<Type> matrix(psi.prevIter());

    for (int cell = 0; cell < psi.mesh().nCells(); cell++)
    {
        matrix.diagList()[cell] = 1.0 / mesh_.deltaT() * mesh_.V(cell);
        matrix.sourceList()[cell] = psi[cell] / mesh_.deltaT() * mesh_.V(cell);
    }

    return matrix;
}