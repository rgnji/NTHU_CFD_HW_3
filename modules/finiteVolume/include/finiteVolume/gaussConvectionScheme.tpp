#pragma once

#include "finiteVolume/gaussConvectionScheme.h"



template<class Type>
gaussConvectionScheme<Type>::gaussConvectionScheme
(
    const orthoSquareMesh& mesh,
    const surfaceField<Type>& faceFlux,
    const Dictionary& dict
)
:
    mesh_(mesh),
    scheme_
    (
        interpolation<Type>::New
        (
            "convectionScheme", 
            mesh, faceFlux, dict
        )
    )
{}


template<class Type>
fvMatrix<Type> gaussConvectionScheme<Type>::fvmDiv
(
    const surfaceField<Type> &phi, 
    const volField<Type> &psi
)
{
    fvMatrix<Type> matrix(psi);
    const surfaceField<Type>& weights = scheme_.weights();

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);
        double flux = phi[f];
        double weight = weights[f];

        matrix.diagList()[owner] += flux * weight;
        matrix.upperList()[nbr] -= flux * (1 - weight);
        matrix.diagList()[nbr] -= flux * (1 - weight);
        matrix.lowerList()[owner] += flux * weight;
    }

    for (int p = 0; p < mesh_.nPatches(); p++)
    {
        const Patch& patch = mesh_.patch(p);
        const PatchField<Type>& pf = psi.boundary(p);
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            matrix.internalCoeffsList()[p][f] += pf.valueInternalCoeffs()[f];
            matrix.boundaryCoeffsList()[p][f] += pf.valueBoundaryCoeffs()[f];
        }
    }

    return matrix;
}