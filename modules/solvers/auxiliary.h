#ifndef auxiliary_H
#define auxiliary_H

#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include <memory>


namespace fvm
{


template<class Type>
fvMatrix<Type> div
(
    const std::unique_ptr<surfaceField<double>>& phi,
    const volField<Type>& psi
);


template<class Type>
fvMatrix<Type> laplacian
(
    const surfaceField<double>& phi,
    const volField<Type>& psi
);


template<class Type>
fvMatrix<Type> ddt
(
    const volField<Type>& psi
);


}


namespace fv
{


template<class Type>
surfaceField<Type> interpolate
(
    const volField<Type>& psi
);


}


#include "auxiliary.tpp"


#endif