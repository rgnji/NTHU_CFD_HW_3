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
    const surfaceField<Type>& faceFlux,
    const Dictionary& dict
)
:
    interpolation<Type>(mesh, faceFlux, dict)
{}


template<class Type>
void interpolationScheme::QUICK<Type>::calcWeights()
{
    for (int f = 0; f < this->mesh_.nFaces(); f++)
        this->weights_[f] = (this->faceFlux_[f] >= 0.0) ? 1.0 : 0.0;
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
        = GaussGradScheme<Type>(mesh, this->faceFlux_).calcGrad(psi);

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int C, D;
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);

        if (this->faceFlux_[f] >= 0.0)
        {
            C = owner;
            D = nbr;
        }
        else 
        {
            C = nbr;
            D = owner;
        }

        Vector dCD = mesh.C(C) - mesh.C(D);
        double phiU = psi[D] - 2 * (dCD & volGrad[C]);
        double corr = 
            this->faceFlux_[f] 
          * (-2.0/8.0 * psi[C] + 3.0/8.0 * psi[D] - 1.0/8.0 * phiU);

        correction[owner] += corr;
        correction[nbr] += - corr;
    }

    return correction;
}