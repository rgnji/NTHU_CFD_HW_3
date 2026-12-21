#pragma once

#include "finiteVolume/GaussGradScheme.h"
#include "finiteVolume/linear.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"


template<class Type>
GaussGradScheme<Type>::GaussGradScheme
(
    const orthoSquareMesh& mesh
)
:
    mesh_(mesh),
    scheme_(interpolationScheme::linear<Type>(mesh))
{}


template<class Type>
volField<typename pTraits<Type>::ascend> GaussGradScheme<Type>::calcGrad
(
    const volField<Type> &vsf
) const
{
    surfaceField<Type> ssf = scheme_.interpolate(vsf);

    return gradf(ssf);
}


template<class Type>
volField<typename pTraits<Type>::ascend> GaussGradScheme<Type>::gradf
(
    const surfaceField<Type>& ssf
) const
{
    volField<typename pTraits<Type>::ascend> volGrad
    (
        "gradf",
        mesh_, 
        Field<typename pTraits<Type>::ascend>(mesh_.nCells()),
        "extrapolatedCalculated"
    );

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);

        typename pTraits<Type>::ascend flux = mesh_.Sf(f) * ssf[f];

        volGrad[owner] += flux;
        volGrad[nbr] += - flux;
    }

    for (int p = 0; p < mesh_.nPatches(); p++)
    {
        const Patch& patch = mesh_.patch(p);
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            volGrad[owner] += mesh_.Sf(start + f) * ssf[start + f];
        }
    }

    for (int c = 0; c < mesh_.nCells(); c++)
    {
        volGrad[c] /= mesh_.V(c);
    }

    volGrad.correctBoundaryConditions();

    return volGrad;
}