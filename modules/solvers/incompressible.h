#ifndef incompressible_H
#define incompressible_H


#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include "utility/Dictionary.h"
#include "utility/Vector.h"
#include "utility/orthoSquareMesh.h"
#include <memory>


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

        void momentumPredictor();

        void pressureCorrector();
};


}


#endif