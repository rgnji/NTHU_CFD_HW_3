#ifndef incompressible_H
#define incompressible_H


#include "auxiliary.h"
#include "field/surfaceField.h"
#include "field/volField.h"
#include "matrix/fvMatrix.h"
#include "utility/Dictionary.h"
#include "utility/Vector.h"
#include "utility/orthoSquareMesh.h"


namespace solvers
{


class incompressible
{
    // Private Member

        //- Mesh
        const orthoSquareMesh& mesh_;

        //- Dictionary
        const Dictionary& dict_;

        // Flow fields

            //- Velocity
            volField<Vector> U_;

            //- Pressure
            volField<double> p_;

            //- Mass flux
            surfaceField<double> phi;

        // Equation matrix

            //- Momentum equation matrix
            fvMatrix<Vector> UEqn;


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