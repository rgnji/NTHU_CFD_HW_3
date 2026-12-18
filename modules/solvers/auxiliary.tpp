#pragma once

#include "auxiliary.h"
#include "finiteVolume/gaussConvectionScheme.h"
#include "finiteVolume/gaussLaplacianScheme.h"
#include "finiteVolume/ddtScheme.h"
#include "finiteVolume/linear.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"


template<class Type>
fvMatrix<Type> fvm::div
(
    const std::unique_ptr<surfaceField<double>>& phi,
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();
    const Dictionary& dict = mesh.dict();

    return gaussConvectionScheme<Type>(mesh, *phi, dict).fvmDiv(psi);
}


template<class Type>
fvMatrix<Type> fvm::laplacian
(
    const surfaceField<double>& phi,
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();
    const Dictionary& dict = mesh.dict();

    return gaussLaplacianScheme<Type>(mesh, phi).fvmLaplacian(psi);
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
surfaceField<Type> fv::interpolate
(
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return interpolationScheme::linear<Type>(mesh).interpolate(psi);
}