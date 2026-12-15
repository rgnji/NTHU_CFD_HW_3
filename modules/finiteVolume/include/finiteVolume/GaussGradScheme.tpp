#pragma once

#include "finiteVolume/GaussGradScheme.h"
#include "finiteVolume/linear.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"


template<class Type>
GaussGradScheme<Type>::GaussGradScheme
(
    const orthoSquareMesh& mesh,
    const surfaceField<Type>& faceFlux
)
:
    mesh_(mesh),
    scheme_(interpolationScheme::linear<Type>(mesh, faceFlux))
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
        mesh_, 
        pTraits<typename pTraits<Type>::ascend>::zero
    );

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);

        typename pTraits<Type>::ascend flux = ssf[f] * mesh_.Sf(f);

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

            volGrad[owner] += ssf[start + f] * mesh_.Sf(start + f);
        }
    }

    for (int c = 0; c < mesh_.nCells(); c++)
    {
        volGrad[c] /= mesh_.V(c);
    }

    return volGrad;
}