#include "auxiliary.h"
#include "finiteVolume/gaussConvectionScheme.h"
#include "finiteVolume/gaussLaplacianScheme.h"
#include "finiteVolume/linear.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"


template<class Type>
fvMatrix<Type> fvmDiv
(
    const surfaceField<Type>& phi,
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();
    const Dictionary& dict = mesh.dict();

    return gaussConvectionScheme<Type>(mesh, phi, dict).fvmDiv(psi);
}


template<class Type>
fvMatrix<Type> fvmLaplacian
(
    const surfaceField<Type>& phi,
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();
    const Dictionary& dict = mesh.dict();

    return gaussLaplacianScheme<Type>(mesh, phi).fvmLaplacian(psi);
}


template<class Type>
surfaceField<Type> interpolate
(
    const volField<Type>& psi
)
{
    const orthoSquareMesh& mesh = psi.mesh();

    return interpolationScheme::linear<Type>(mesh).interpolate(psi);
}