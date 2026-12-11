#pragma once

#include "linear.h"
#include "field/surfaceField.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"
#include "utility/Vector.h"
#include <cstdlib>


template<class Type>
interpolationScheme::linear<Type>::linear(const Dictionary& dict)
:
    interpolation<Type>(dict)
{}


template<class Type>
surfaceField<double> interpolationScheme::linear<Type>::weights
(
    const surfaceField<double>& phi
) const
{
    const orthoSquareMesh& mesh(phi.mesh());
    surfaceField<double> weights(mesh);

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);
        Vector ownerCenter = mesh.C(owner);
        Vector nbrCenetr = mesh.C(nbr);
        Vector faceCenter = mesh.Cf(f);
        Vector faceN = mesh.Sf(f) / mesh.magSf(f);

        double dOwner = abs((ownerCenter - faceCenter) & faceN);
        double dNbr = abs((nbrCenetr - faceCenter) & faceN);

        weights[f] = dNbr / (dOwner + dNbr);
    }
}