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
    volField<Type>&
);


template<class Type>
fvMatrix<Type> laplacian
(
    const surfaceField<double>&,
    volField<Type>&
);


template<class Type>
fvMatrix<Type> laplacian
(
    const volField<double>&,
    volField<Type>&
);


template<class Type>
fvMatrix<Type> ddt
(
    volField<Type>&
);


}  // end namespace fvm


namespace fvc 
{



inline volField<double> div
(
    const surfaceField<double>&
);


template<class Type>
volField<typename pTraits<Type>::ascend> grad
(
    const volField<Type>&
);


inline surfaceField<double> flux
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
linearSolver::SolverPerformance solve(fvMatrix<Type>);


inline void constrainHbyA
(
    volField<Vector>&, 
    const volField<Vector>&
);


}  // end namespace fv


#include "auxiliary.tpp"


#endif