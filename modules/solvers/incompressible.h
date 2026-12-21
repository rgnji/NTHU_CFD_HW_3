#ifndef incompressible_H
#define incompressible_H


#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include "linearSolver/linearSolver.h"
#include "utility/Dictionary.h"
#include "utility/Vector.h"
#include "utility/orthoSquareMesh.h"
#include <memory>
#include <string>


namespace solvers
{


class incompressible
{
    // Private Member

        //- Mesh
        const orthoSquareMesh& mesh_;

        //- Dictionary
        const Dictionary& dict_;

        // Properties

            //- Viscosity
            double mu_;

            //- Reference pressure
            double pRefValue_;

            //- Reference cell
            int pRefCell_;

        // Flow fields

            //- Velocity
            volField<Vector> U_;

            //- Pressure
            volField<double> p_;

            //- Mass flux
            surfaceField<double> phi_;

        // Equation matrix

            //- Momentum equation matrix
            std::unique_ptr<fvMatrix<Vector>> UEqn_;


public:

    // Constructor

        //- Construct from mesh
        incompressible
        (
            const orthoSquareMesh& mesh, 
            const Dictionary& dict
        );
        

    // Member Functions

        //- Solve the momentum equation, return the solver performance
        //  (maximum over the velocity components)
        linearSolver::SolverPerformance momentumPredictor();

        //- Solve the pressure equation and correct phi, p and U,
        //  return the performance of the pressure solve
        linearSolver::SolverPerformance pressureCorrector();

        //- Print the continuity errors of the corrected mass flux
        void continuityErrors() const;

        //- Write cell centres, U and p as csv: x,y,u,v,p
        void write(const std::string& path) const;
};


}


#endif