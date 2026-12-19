#pragma once

#include "finiteVolume/gaussConvectionScheme.h"


template<class Type>
gaussConvectionScheme<Type>::gaussConvectionScheme
(
    const orthoSquareMesh& mesh,
    const surfaceField<Type>& phi
)
:
    mesh_(mesh),
    scheme_
    (
        interpolation<Type>::New
        (
            "convectionScheme", 
            mesh, phi, mesh.dict()
        )
    ),
    phi_(phi)
{}


template<class Type>
fvMatrix<Type> gaussConvectionScheme<Type>::fvmDiv
(
    const volField<Type> &psi
)
{
    fvMatrix<Type> matrix(psi);
    const surfaceField<Type>& weights = scheme_.weights();

    for (int f = 0; f < mesh_.nInternalFaces(); f++)
    {
        int owner = mesh_.owner(f);
        int nbr = mesh_.neighbor(f);
        double flux = phi_[f];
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


template<class Type>
volField<Type> gaussConvectionScheme<Type>::fvcDiv()
{
    const orthoSquareMesh& mesh = phi_.mesh();
    Field<Type> res(mesh.nCells());

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);

        res[owner] += phi_[f] * mesh.magSf(f);
        res[nbr] += phi_[f] * mesh.magSf(f);
    }

    return res;
}