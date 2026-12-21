#ifndef simpleControl_H
#define simpleControl_H


#include "linearSolver/linearSolver.h"
#include "utility/Dictionary.h"
#include <map>
#include <string>


/*---------------------------------------------------------------------------*\
                        Class simpleControl
\*---------------------------------------------------------------------------*/

//  Controls the SIMPLE outer loop.
//
//  Reads the "outerIterations" sub-dictionary:
//
//      "outerIterations":
//      {
//          "maxIter": 3000,
//          "tolerance": 1e-6,        // initial residual of every field
//          "writeInterval": 500      // optional, 0 = only write at the end
//      }
//
//  Usage:
//
//      while (simple.loop())
//      {
//          simple.setResidual("U", solver.momentumPredictor());
//          simple.setResidual("p", solver.pressureCorrector());
//      }

class simpleControl
{
    // Private Data

        //- Maximum number of outer iterations
        int maxIter_;

        //- Convergence tolerance on the initial residuals
        double tolerance_;

        //- Write every writeInterval_ iterations (0: never during the loop)
        int writeInterval_;

        //- Current iteration (0 before the first call to loop())
        int iter_ = 0;

        //- True once all residuals are below tolerance
        bool converged_ = false;

        //- Initial residual of the first solve of each field
        //  in the current iteration
        std::map<std::string, double> residuals_;


    // Private Member Functions

        //- True if every recorded residual is below the tolerance
        bool criteriaSatisfied() const;


public:

    // Constructor

        //- Construct from the root dictionary
        explicit simpleControl(const Dictionary& dict);


    // Member Functions

        //- Check convergence of the previous iteration and advance.
        //  Returns false when converged or maxIter is reached.
        bool loop();

        //- Record the residual of a field for the current iteration.
        //  Only the first solve of each field per iteration is used,
        //  as in OpenFOAM's residualControl.
        void setResidual
        (
            const std::string& field,
            const linearSolver::SolverPerformance& perf
        );

        //- True if results should be written this iteration
        bool writeTime() const;

        //- Current iteration
        int iter() const
        {
            return iter_;
        }

        //- True if the loop ended because the residuals converged
        bool converged() const
        {
            return converged_;
        }
};


#endif
