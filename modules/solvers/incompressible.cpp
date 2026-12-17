#include "incompressible.h"


solvers::incompressible::incompressible
(
    const orthoSquareMesh& mesh,
    const Dictionary& dict
)
:
    mesh_(mesh),
    dict_(dict),
    U_("U", mesh, dict),
    p_("p", mesh, dict),
    phi(mesh),
    UEqn(U_)
{}