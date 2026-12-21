#include "auxiliary.h"
#include "field/surfaceField.h"
#include "incompressible.h"
#include <memory>


linearSolver::SolverPerformance solvers::incompressible::momentumPredictor()
{
    using namespace fv;

    auto& U(U_);
    auto& phi(phi_);

    const surfaceField<double> phiU
    (
        mesh_,
        mu_ * mesh_.magSf()
    );

    UEqn_ = std::make_unique<fvMatrix<Vector>>
    (
        fvm::div(phi, U)
      - fvm::laplacian(phiU, U)
    );
    fvMatrix<Vector>& UEqn = *UEqn_;

    UEqn.relax();
    const linearSolver::SolverPerformance perf = solve(UEqn == - fvc::grad(p_));
    U.correctBoundaryConditions();

    return perf;
}