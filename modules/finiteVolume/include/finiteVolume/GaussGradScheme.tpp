#pragma once

#include "GaussGradScheme.h"
#include "interpolation/linear.h"
#include "utility/orthoSquareMesh.h"


template<class Type>
GaussGradScheme<Type>::GaussGradScheme()
:
    scheme_(interpolationScheme::linear<Type>())
{}


template<class Type>
volField<Type> GaussGradScheme<Type>::calcGrad(const volField<Type> &field) 
const
{
    const orthoSquareMesh& mesh(field.mesh());
    volField<Type> grad(mesh, 0.0);

    surfaceField<double> weights = scheme_.weights(field);

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);
        double valueOwner = field[owner];
        double valueNbr = field[nbr];

        Type value = valueOwner * weights[f] + valueNbr * (1 - weights[f]);
        
        // Outer product
        grad[owner] += mesh.Sf(f) * value;
        grad[nbr] += mesh.Sf(f) * value;
    }

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);
        const PatchField<Type>& pf = field.boundary(p);

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            // Outer product
            grad[owner] += mesh.Sf(f) * pf[f];
        }
    }

    for (int c = 0; c < mesh.nCells(); c++)
    {
        grad[c] /= mesh.V(c);
    }

    return grad;
}


template<class Type>
surfaceField<Type> GaussGradScheme<Type>::gradf(const volField<Type>& field) const
{
    const orthoSquareMesh& mesh(field.mesh());
    surfaceField<Type> grad(mesh, 0.0);

    surfaceField<double> weights = scheme_.weights(field);

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);
        double valueOwner = field[owner];
        double valueNbr = field[nbr];

        Type value = valueOwner * weights[f] + valueNbr * (1 - weights[f]);
        
        grad[f] += value * mesh.deltaCoeffs(f);
    }

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);
        const PatchField<Type>& pf = field.boundary(p);
        const int& start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            grad[f] +=
                field[owner] * pf.gradientInternalCoeffs()[f]
              + pf.gradientBoundaryCoeffs()[f];
        }
    }

    return grad;
}