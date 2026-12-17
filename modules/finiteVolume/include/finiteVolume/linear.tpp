#pragma once

#include "finiteVolume/linear.h"
#include "utility/orthoSquareMesh.h"
#include <cstdlib>


template<class Type>
interpolationScheme::linear<Type>::linear
(
    const orthoSquareMesh& mesh,
    const surfaceField<Type>& phi,
    const Dictionary& dict
)
:
    interpolation<Type>(mesh)
{}


template<class Type>
interpolationScheme::linear<Type>::linear
(
    const orthoSquareMesh& mesh
)
:
    interpolation<Type>(mesh)
{}


template<class Type>
void interpolationScheme::linear<Type>::calcWeights()
{
    for (int f = 0; f < this->mesh_.nInternalFaces(); f++)
    {
        int owner = this->mesh_.owner(f);
        int nbr = this->mesh_.neighbor(f);
        Vector ownerCenter = this->mesh_.C(owner);
        Vector nbrCenetr = this->mesh_.C(nbr);
        Vector faceCenter = this->mesh_.Cf(f);
        Vector faceN = this->mesh_.Sf(f) / this->mesh_.magSf(f);

        double dOwner = abs((ownerCenter - faceCenter) & faceN);
        double dNbr = abs((nbrCenetr - faceCenter) & faceN);

        this->weights_[f] = dNbr / (dOwner + dNbr);
    }
}