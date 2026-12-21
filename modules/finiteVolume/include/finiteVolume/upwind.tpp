#pragma once

#include "finiteVolume/upwind.h"


template<class Type>
interpolationScheme::upwind<Type>::upwind
(
    const orthoSquareMesh& mesh,
    const surfaceField<double>& phi,
    const Dictionary& dict
)
:
    interpolation<Type>(mesh),
    phi_(phi)
{}


template<class Type>
surfaceField<double> interpolationScheme::upwind<Type>::calcWeights() const
{
    surfaceField<double> res(this->mesh());
    for (int f = 0; f < this->mesh_.nFaces(); f++)
        res[f] = (phi_[f] >= 0.0) ? 1.0 : 0.0;
    return res;
}