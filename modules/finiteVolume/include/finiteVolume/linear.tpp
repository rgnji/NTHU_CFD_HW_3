#pragma once

#include "finiteVolume/linear.h"
#include "utility/orthoSquareMesh.h"
#include <cstdlib>


template<class Type>
interpolationScheme::linear<Type>::linear
(
    const orthoSquareMesh& mesh,
    const surfaceField<double>& phi,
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
surfaceField<double> interpolationScheme::linear<Type>::calcWeights() const
{
    surfaceField<double> res(this->mesh());
    for (int f = 0; f < this->mesh_.nInternalFaces(); f++)
    {
        int owner = this->mesh_.owner(f);
        int nbr = this->mesh_.neighbor(f);
        Vector ownerCenter = this->mesh_.C(owner);
        Vector nbrCenetr = this->mesh_.C(nbr);
        Vector faceCenter = this->mesh_.Cf(f);
        Vector faceN = this->mesh_.Sf(f) / this->mesh_.magSf(f);

        double dOwner = std::abs((ownerCenter - faceCenter) & faceN);
        double dNbr = std::abs((nbrCenetr - faceCenter) & faceN);

        res[f] = dNbr / (dOwner + dNbr);
    }
    return res;
}