#pragma once

#include "finiteVolume/upwind.h"


template<class Type>
interpolationScheme::upwind<Type>::upwind
(
    const orthoSquareMesh& mesh,
    const surfaceField<Type>& phi,
    const Dictionary& dict
)
:
    interpolation<Type>(mesh),
    phi_(phi)
{}


template<class Type>
void interpolationScheme::upwind<Type>::calcWeights()
{
    for (int f = 0; f < this->mesh_.nFaces(); f++)
        this->weights_[f] = (phi_.get(f) >= 0.0) ? 1.0 : 0.0;
}