#include "field/surfaceField.h"
#include "field/volField.h"
#include "incompressible.h"

#include "auxiliary.h"
#include "matrix/fvMatrix.h"
#include <memory>


linearSolver::SolverPerformance solvers::incompressible::pressureCorrector()
{
    using namespace fv;

    volField<double>& p(p_);
    volField<Vector>& U(U_);
    surfaceField<double>& phi(phi_);

    const auto& UEqn(*UEqn_);

    volField<double> rAU = 1.0 / UEqn.A();
    volField<Vector> HbyA = UEqn.H() * rAU;
    constrainHbyA(HbyA, U);
    surfaceField<double> phiHbyA = fvc::flux(HbyA);

    p.storePrevIter();
    fvMatrix<double> pEqn
    (
        fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
    );
    pEqn.setReference(pRefCell_, pRefValue_);
    const linearSolver::SolverPerformance perf = pEqn.solve();

    phi = phiHbyA - pEqn.flux();
    continuityErrors();
    p.relax();
    p.correctBoundaryConditions();

    U = HbyA - rAU * fvc::grad(p);
    U.correctBoundaryConditions();

    return perf;
}