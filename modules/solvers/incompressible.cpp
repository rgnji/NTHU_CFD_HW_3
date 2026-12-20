#include "incompressible.h"
#include "auxiliary.h"
#include <memory>


using namespace fv;

solvers::incompressible::incompressible
(
    const orthoSquareMesh& mesh,
    const Dictionary& dict
)
:
    mesh_(mesh),
    dict_(dict),
    mu_(dict.get<double>("viscosity")),
    U_("U", mesh, dict.subDict("0").subDict("U")),
    p_("p", mesh, dict.subDict("0").subDict("p")),
    phi_
    (
        std::make_unique<surfaceField<double>>
        (
            fvc::flux(U_)
        )
    )
{}