#pragma once

#include "field/PatchField.h"
#include "finiteVolume/gaussLaplacianScheme.h"
#include "utility/Patch.h"


template<class Type>
gaussLaplacianScheme<Type>::gaussLaplacianScheme
(
    const orthoSquareMesh& mesh,
    const surfaceField<double>& phi
)
:
    mesh_(mesh),
    phi_(phi)
{}


template<class Type>
fvMatrix<Type> gaussLaplacianScheme<Type>::fvmLaplacian
(
    volField<Type>& psi
)
{
    fvMatrix<Type> matrix(psi);

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);

        double flux = phi_[f] * mesh_.deltaCoeffs(f);

        matrix.diagList()[owner] -= flux;
        matrix.upperList()[f] += flux;
        matrix.diagList()[nbr] -= flux;
        matrix.lowerList()[f] += flux;
    }

    for (int p = 0; p < mesh_.nPatches(); p++)
    {
        const Patch& patch = mesh_.patch(p);
        const PatchField<Type>& pf = psi.boundary(p);
        const auto& gradientInternalCoeffs = pf.gradientInternalCoeffs();
        const auto& gradientBoundaryCoeffs = pf.gradientBoundaryCoeffs();
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int face = start + f;
            Type flux = phi_[face] * mesh_.deltaCoeffs(face);
            matrix.internalCoeffsList()[p][f] += gradientInternalCoeffs[f] * flux;
            matrix.boundaryCoeffsList()[p][f] -= gradientBoundaryCoeffs[f] * flux;
        }
    }

    return matrix;
}


template<class Type>
fvMatrix<Type> gaussLaplacianScheme<Type>::fvmLaplacian
(
    volField<Type>&& psi
)
{
    return fvmLaplacian(psi);
}