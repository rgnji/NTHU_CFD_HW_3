#pragma once

#include "auxiliary.h"
#include "finiteVolume/gaussConvectionScheme.h"
#include "finiteVolume/gaussLaplacianScheme.h"
#include "finiteVolume/ddtScheme.h"
#include "finiteVolume/GaussGradScheme.h"
#include "finiteVolume/linear.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"
#include <utility>


namespace fv
{


template<class Type>
fvMatrix<Type> fvm::div
(
    const surfaceField<double>& phi,
    volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();
    const Dictionary& dict = mesh.dict();

    return gaussConvectionScheme<Type>(mesh, phi).fvmDiv(psi);
}


template<class Type>
fvMatrix<Type> fvm::laplacian
(
    const surfaceField<double>& phi,
    volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return gaussLaplacianScheme<Type>(mesh, phi).fvmLaplacian(psi);
}


template<class Type>
fvMatrix<Type> fvm::laplacian
(
    const volField<double>& phi, 
    volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    surfaceField<double> gammaMagSf 
        = fvc::interpolate(phi) * mesh.magSf();

    return gaussLaplacianScheme<Type>
    (
        mesh,
        gammaMagSf
    ).fvmLaplacian(psi);
}


template<class Type>
fvMatrix<Type> fvm::ddt
(
    volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return ddtScheme<Type>(mesh).fvmDdt(psi);
}


inline volField<double> fvc::div(const surfaceField<double>& phi)
{
    const orthoSquareMesh& mesh = phi.mesh();
    volField<double> res
    (
        "",
        mesh,
        Field<double>(mesh.nCells())
    );

    for (int f = 0; f < mesh.nInternalFaces(); f++)
    {
        int owner = mesh.owner(f);
        int nbr = mesh.neighbor(f);

        res[owner] += phi[f];
        res[nbr] -= phi[f];
    }

    for (int p = 0; p < mesh.nPatches(); p++)
    {
        const Patch& patch = mesh.patch(p);
        const int start = patch.startFace();

        for (int f = 0; f < patch.nFaces(); f++)
        {
            int owner = patch.faceCells(f);

            res[owner] += phi[start + f];
        }
    }
    
    res /= mesh.V();

    return res;
}


template<class Type>
volField<typename pTraits<Type>::ascend> fvc::grad
(
    const volField<Type> &psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return GaussGradScheme<Type>(mesh).calcGrad(psi);
}


inline surfaceField<double> fvc::flux(const volField<Vector>& psi)
{
    auto phi(interpolate(psi));
    return std::move(phi & psi.mesh().Sf());
}


template<class Type>
surfaceField<Type> fvc::interpolate
(
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return interpolationScheme::linear<Type>(mesh).interpolate(psi);
}


inline void constrainHbyA(volField<Vector>& HbyA, const volField<Vector>& U)
{
    for (int p = 0; p < U.boundary().size(); p++)
        if (!U.boundary(p).assignable())
            HbyA.boundaryRef(p) = U.boundary(p);
}


template<class Type>
linearSolver::SolverPerformance solve(fvMatrix<Type> matrix)
{
    return matrix.solve();
}


}  // end namespace fv
