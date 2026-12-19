#ifndef auxiliary_H
#define auxiliary_H

#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include "utility/Vector.h"
#include "utility/pTraits.h"


namespace fv
{


namespace fvm
{


template<class Type>
fvMatrix<Type> div
(
    const surfaceField<double>&,
    const volField<Type>&
);


template<class Type>
fvMatrix<Type> laplacian
(
    const surfaceField<double>&,
    const volField<Type>&
);


template<class Type>
fvMatrix<typename pTraits<Type>::product> laplacian
(
    const volField<Type>&,
    const volField<Type>&
);


template<class Type>
fvMatrix<Type> ddt
(
    const volField<Type>&
);


}  // end namespace fvm


namespace fvc 
{


template<class Type>
volField<Type> div
(
    const surfaceField<Type>&
);


template<class Type>
volField<typename pTraits<Type>::ascend> grad
(
    const volField<Type>&
);


surfaceField<double> flux
(
    const volField<Vector>&
);


template<class Type>
surfaceField<Type> interpolate
(
    const volField<Type>&
);


}  // end namespace fvc


template<class Type>
void solve(fvMatrix<Type>);


}  // end namespace fv


#include "auxiliary.tpp"


#endif