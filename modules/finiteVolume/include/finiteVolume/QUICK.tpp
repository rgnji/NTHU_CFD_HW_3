#pragma once

#include "finiteVolume/QUICK.h"
#include "finiteVolume/GaussGradScheme.h"
#include "utility/Patch.h"
#include "utility/Vector.h"
#include "utility/orthoSquareMesh.h"
#include "utility/pTraits.h"
#include "field/PatchField.h"
#include "field/volField.h"


template<class Type>
interpolationScheme::QUICK<Type>::QUICK
(
    const orthoSquareMesh& mesh,
    const surfaceField<double>& phi,
    const Dictionary& dict
)
:
    interpolation<Type>(mesh),
    phi_(phi)
{}


template<class Type>
surfaceField<double> interpolationScheme::QUICK<Type>::calcWeights() const
{
    surfaceField<double> res(this->mesh());
    for (int f = 0; f < this->mesh_.nFaces(); f++)
        res[f] = (phi_[f] >= 0.0) ? 1.0 : 0.0;
    return res;
}


template<class Type>
Field<Type> interpolationScheme::QUICK<Type>::correction
(
    const volField<Type> &psi
) const
{
    const orthoSquareMesh& mesh = this->mesh_;
    Field<Type> correction(mesh.nCells());

    volField<typename pTraits<Type>::ascend> volGrad
        = GaussGradScheme<Type>(mesh).calcGrad(psi);

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int C, D;
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);

        if (phi_[f] >= 0.0)
        {
            C = owner;
            D = nbr;
        }
        else 
        {
            C = nbr;
            D = owner;
        }

        Vector dCD = mesh.C(D) - mesh.C(C);
        Type phiU = psi[D] - 2 * (dCD & volGrad[C]);
        Type corr = 
            phi_[f] 
          * (-2.0/8.0 * psi[C] + 3.0/8.0 * psi[D] - 1.0/8.0 * phiU);

        correction[owner] += corr;
        correction[nbr] += - corr;
    }

    return correction;
}