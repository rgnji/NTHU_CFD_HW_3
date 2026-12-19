#include "auxiliary.h"
#include "field/surfaceField.h"
#include "incompressible.h"
#include <memory>


void solvers::incompressible::momentumPredictor()
{
    using namespace fv;

    auto& U(U_);

    phi_ = std::make_unique<surfaceField<double>>
    (
        mesh_,
        fvc::interpolate(U) & mesh_.Sf()
    );
    surfaceField<double>& phi(*phi_);

    const surfaceField<double> phiU
    (
        mesh_,
        mu_ * mesh_.magSf()
    );

    UEqn_ = std::make_unique<fvMatrix<Vector>>
    (
        fvm::ddt(U) + fvm::div(phi, U)
      - fvm::laplacian(phiU, U)
    );
    fvMatrix<Vector>& UEqn = *UEqn_;

    UEqn.relax();
    solve(UEqn == - fvc::grad(p_));
    U.correctBoundaryConditions();
}