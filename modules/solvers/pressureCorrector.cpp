#include "field/surfaceField.h"
#include "field/volField.h"
#include "incompressible.h"

#include "auxiliary.h"
#include "matrix/fvMatrix.h"
#include <memory>


void solvers::incompressible::pressureCorrector()
{
    using namespace fv;

    volField<double>& p(p_);
    volField<Vector>& U(U_);

    const auto& UEqn(*UEqn_);

    volField<double> rAU("rAU", mesh_, 1.0 / UEqn.A());
    volField<Vector> HbyA("HbyA", mesh_, UEqn.H() * rAU);

    surfaceField<double> phiHbyA(fvc::flux(HbyA));

    fvMatrix<double> pEqn
    (
        fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
    );

    pEqn.solve();
    phi_ = std::make_unique<surfaceField<double>>
    (
        phiHbyA - pEqn.flux()
    );
    p.relax();

    U = HbyA - rAU * fvc::grad(p);
    U.correctBoundaryConditions();
}