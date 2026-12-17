#include "auxiliary.h"
#include "incompressible.h"


void solvers::incompressible::momentumPredictor()
{
    phi = interpolate(U_) & ;

    UEqn =
    (
        fvmDiv()
    )
}