#pragma once

#include "field/surfaceField.h"
#include "finiteVolume/interpolation.h"
#include "field/PatchField.h"
#include "field/volField.h"
#include "utility/Patch.h"
#include "utility/VectorSpace.h"
#include "utility/pTraits.h"


template<class Type>
interpolation<Type>::interpolation
(
    const orthoSquareMesh& mesh
)
:
    mesh_(mesh)
{}


template<class Type>
surfaceField<Type> interpolation<Type>::interpolate(const volField<Type>& psi)
const
{
    surfaceField<Type> flux(mesh_);
    surfaceField<double> weights = calcWeights();

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);

        flux[f] += weights[f] * psi[owner] + (1 - weights[f]) * psi[nbr];
    }

    for (int p = 0; p < mesh_.nPatches(); p++)
    {
        const Patch& patch = mesh_.patch(p);
        const PatchField<Type>& pf = psi.boundary(p);
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            for (int n = 0; n < pTraits<Type>::nComponents; n++)
            {
                component(flux[start + f], n) += 
                    component(psi[owner], n)
                  * component(pf.valueInternalCoeffs()[f], n)
                  + component(pf.valueBoundaryCoeffs()[f], n);
            }
        }
    }

    return flux;
}