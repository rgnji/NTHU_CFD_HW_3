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
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();
    const Dictionary& dict = mesh.dict();

    return gaussConvectionScheme<Type>(mesh, phi, dict).fvmDiv(psi);
}


template<class Type>
fvMatrix<Type> fvm::laplacian
(
    const surfaceField<double>& phi,
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return gaussLaplacianScheme<Type>(mesh, phi).fvmLaplacian(psi);
}


template<class Type>
fvMatrix<typename pTraits<Type>::product> fvm::laplacian
(
    const volField<Type>& A, 
    const volField<Type>& B
)
{
    const orthoSquareMesh& mesh = A.mesh();

    return gaussLaplacianScheme<Type>
    (
        mesh,
        surfaceField<Type>(mesh, pTraits<Type>::zero)
    ).fvmLaplacian(A * B);
}


template<class Type>
fvMatrix<Type> fvm::ddt
(
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return ddtScheme<Type>(mesh).fvmDdt(psi);
}


template<class Type>
volField<Type> fvc::div(const surfaceField<Type>& phi)
{
    const orthoSquareMesh& mesh = phi.mesh();

    return gaussConvectionScheme<Type>(mesh, phi).fvcDiv();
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


surfaceField<double> fvc::flux(const volField<Vector>& psi)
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


template<class Type>
void solve(fvMatrix<Type> matrix)
{
    matrix.solve();
}


}  // end namespace fv
