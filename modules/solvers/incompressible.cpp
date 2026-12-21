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
    pRefValue_(dict.subDict("0").subDict("p").get<double>("refValue")),
    pRefCell_(dict.subDict("0").subDict("p").get<int>("refCell")),
    U_("U", mesh, dict.subDict("0").subDict("U")),
    p_("p", mesh, dict.subDict("0").subDict("p")),
    phi_(fvc::flux(U_))
{}