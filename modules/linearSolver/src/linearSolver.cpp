#include "linearSolver/linearSolver.h"
#include "utility/Dictionary.h"


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

linearSolver::linearSolver
(
    double tolerance,
    double relTol,
    int maxIter
)
:
    tolerance_(tolerance),
    relTol_(relTol),
    maxIter_(maxIter)
{}


linearSolver::linearSolver(const Dictionary& dict)
:
    tolerance_(dict.get<double>("tolerance")),
    relTol_(dict.get<double>("relTol")),
    maxIter_(dict.get<double>("maxIter"))
{}

