#pragma once

#include "field/PatchField.h"
#include "finiteVolume/gaussLaplacianScheme.h"
#include "utility/Patch.h"


template<class Type>
gaussLaplacianScheme<Type>::gaussLaplacianScheme
(
    const orthoSquareMesh& mesh,
    const surfaceField<Type>& phi
)
:
    mesh_(mesh),
    phi_(phi)
{}


template<class Type>
fvMatrix<Type> gaussLaplacianScheme<Type>::fvmLaplacian
(
    const volField<Type>& psi
)
{
    fvMatrix<Type> matrix(psi);

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);

        Type flux = phi_[f] * mesh_.deltaCoeffs(f);

        matrix.diagList()[owner] -= flux;
        matrix.upperList()[nbr] += flux;
        matrix.diagList()[nbr] -= flux;
        matrix.lowerList()[owner] += flux;
    }

    for (int p = 0; p < mesh_.nPatches(); p++)
    {
        const Patch& patch = mesh_.patch(p);
        const PatchField<Type>& pf = psi.boundary(p);
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            matrix.internalCoeffsList()[p][f] -= pf.gradientInternalCoeffs()[f];
            matrix.boundaryCoeffsList()[p][f] -= pf.gradientBoundaryCoeffs()[f];
        }
    }

    return matrix;
}