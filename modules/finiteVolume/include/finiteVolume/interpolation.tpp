#pragma once

#include "finiteVolume/interpolation.h"
#include "field/PatchField.h"
#include "field/volField.h"
#include "utility/Patch.h"


template<class Type>
interpolation<Type>::interpolation
(
    const orthoSquareMesh& mesh
)
:
    mesh_(mesh),
    weights_(mesh)
{}


template<class Type>
surfaceField<Type> interpolation<Type>::interpolate(const volField<Type>& psi)
const
{
    surfaceField<Type> flux(mesh_);

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);

        flux += weights_[f] * psi[owner] + (1 - weights_[f]) * psi[nbr];
    }

    for (int p = 0; p < mesh_.nPatches(); p++)
    {
        const Patch& patch = mesh_.patch(p);
        const PatchField<Type>& pf = psi.boundary(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            flux +=
                psi[owner] * pf.valueInternalCoeffs()
              + pf.valueBoundaryCoeffs();
        }
    }

    return flux;
}