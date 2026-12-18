#include "auxiliary.h"
#include "field/surfaceField.h"
#include "incompressible.h"
#include <memory>


void solvers::incompressible::momentumPredictor()
{
    auto& U(U_);

    phi = std::make_unique<surfaceField<double>>
    (
        mesh_,
        fv::interpolate(U_) & mesh_.Sf()
    );

    const surfaceField<double> phiU
    (
        mesh_,
        mu_ * mesh_.magSf()
    );

    UEqn =
        std::make_unique<fvMatrix<Vector>>
        (
           fvm::ddt(U) + fvm::div(phi, U) + fvm::laplacian(phiU, U)
        );

    UEqn->solve();
    U.correctBoundaryConditions();
}