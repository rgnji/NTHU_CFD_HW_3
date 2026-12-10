#ifndef linearSolver_H
#define linearSolver_H

#include "utility/runTimeSelection.h"
#include <vector>


class lduMatrix;

class Dictionary;


class linearSolver
{
public:

    struct SolverPerformance
    {
        double initialResidual = 0.0;
        double finalResidual   = 0.0;
        int    nIterations     = 0;
        bool   converged       = false;
    };


protected:

    double tolerance_;
    double relTol_;
    int maxIter_;

    bool converged(const SolverPerformance& perf) const
    {
        return perf.finalResidual < tolerance_
            || perf.finalResidual < relTol_ * perf.initialResidual;
    }


public:

    // Constructor

        // Construct from components
        linearSolver
        (
            double tolerance,
            double relTol,
            int maxIter
        );

        // Construct from dictionary
        linearSolver(const Dictionary& dict);


    // Destructor
    virtual ~linearSolver() = default;


    // Runtime selection
    defineTable
    (
        linearSolver,
        (const Dictionary& dict),
        (dict)
    );


    // Member Functions

        //- Solve linear system and return residual
        virtual SolverPerformance solve
        (
            const lduMatrix& A,
            std::vector<double>& x,
            const std::vector<double>& b
        ) const = 0;
};


#endif