#ifndef auxiliary_H
#define auxiliary_H

#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"


template<class Type>
fvMatrix<Type> fvmDiv
(
    const surfaceField<Type>& phi,
    const volField<Type>& psi
);


template<class Type>
fvMatrix<Type> fvmLaplacian
(
    const surfaceField<Type>& phi,
    const volField<Type>& psi
);


template<class Type>
surfaceField<Type> interpolate
(
    const volField<Type>& psi
);


#endif