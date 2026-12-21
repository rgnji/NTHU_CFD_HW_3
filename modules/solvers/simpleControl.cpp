#include "simpleControl.h"
#include <iostream>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

simpleControl::simpleControl(const Dictionary& dict)
:
    maxIter_
    (
        static_cast<int>(dict.subDict("outerIterations").get<double>("maxIter"))
    ),
    tolerance_(dict.subDict("outerIterations").get<double>("tolerance")),
    writeInterval_
    (
        dict.subDict("outerIterations").getOrDefault<int>("writeInterval", 0)
    )
{}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

bool simpleControl::criteriaSatisfied() const
{
    if (residuals_.empty())
    {
        return false;
    }

    for (const auto& [field, residual] : residuals_)
    {
        if (residual > tolerance_)
        {
            return false;
        }
    }

    return true;
}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

bool simpleControl::loop()
{
    // Check the iteration that has just finished
    if (iter_ > 0 && criteriaSatisfied())
    {
        converged_ = true;
        std::cout << "\nSIMPLE solution converged in "
                  << iter_ << " iterations\n\n";
        return false;
    }

    if (iter_ >= maxIter_)
    {
        std::cout << "\nSIMPLE solution not converged within "
                  << maxIter_ << " iterations\n\n";
        return false;
    }

    // Start the next iteration
    residuals_.clear();
    ++iter_;
    std::cout << "\nIteration = " << iter_ << "\n";

    return true;
}


void simpleControl::setResidual
(
    const std::string& field,
    const linearSolver::SolverPerformance& perf
)
{
    // emplace does nothing if the field already has a residual
    // in this iteration, so only the first solve is kept
    residuals_.emplace(field, perf.initialResidual);
}


bool simpleControl::writeTime() const
{
    return writeInterval_ > 0 && iter_ % writeInterval_ == 0;
}
