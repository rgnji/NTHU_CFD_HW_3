#include "incompressible.h"
#include "auxiliary.h"
#include <cmath>
#include <format>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>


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


// * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * * * //

void solvers::incompressible::continuityErrors() const
{
    // fvc::div returns the divergence per unit volume, so multiply by V
    // to get the net mass imbalance of each cell
    const volField<double> divPhi = fvc::div(phi_);

    double sumLocal = 0.0;
    double global = 0.0;
    for (int c = 0; c < mesh_.nCells(); c++)
    {
        const double imbalance = divPhi[c] * mesh_.V(c);
        sumLocal += std::abs(imbalance);
        global += imbalance;
    }

    std::cout << "continuity errors : sum local = " << sumLocal
              << ", global = " << global << "\n";
}


void solvers::incompressible::write(const std::string& path) const
{
    std::ofstream file(path);
    if (!file)
    {
        throw std::runtime_error("Cannot open " + path + " for writing");
    }

    file << "x,y,u,v,p\n";
    for (int c = 0; c < mesh_.nCells(); c++)
    {
        const Vector C = mesh_.C(c);
        file << std::format
        (
            "{:.8e},{:.8e},{:.8e},{:.8e},{:.8e}\n",
            C.x, C.y, U_[c].x, U_[c].y, p_[c]
        );
    }

    std::cout << "Writing " << path << "\n";
}
