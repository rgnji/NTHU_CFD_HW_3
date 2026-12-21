#include "linearSolver/GaussSeidel.h"
#include "utility/runTimeSelection.h"
#include "matrix/lduMatrix.h"


addToTable(linearSolver, GaussSeidel);


void GaussSeidel::sweep
(
    const lduMatrix& A,
    std::vector<double>& x,
    const std::vector<double>& b
) const
{
    const auto& diag  = A.diag();
    const auto& upper = A.upper();
    const auto& lower = A.lower();
    const auto& u     = A.upperAddr();
    const auto& os    = A.ownerStart();

    const int nCells = static_cast<int>(x.size());

    // Right-hand side minus lower triangle
    std::vector<double> bPrime(b);

    for (int p=0; p<nCells; p++)
    {
        double xP = bPrime[p];

        for (int f=os[p]; f<os[p + 1]; f++)
            xP -= upper[f] * x[u[f]];

        xP /= diag[p];

        for (int f=os[p]; f<os[p + 1]; f++)
            bPrime[u[f]] -= lower[f] * xP;

        x[p] = xP;
    }
}


GaussSeidel::SolverPerformance GaussSeidel::solve
(
    const lduMatrix& A,
    std::vector<double>& x,
    const std::vector<double>& b
) const
{
    SolverPerformance perf;

    // Residuals are scaled so that they do not depend on the size of
    // the coefficients or on a constant offset of x (see lduMatrix)
    const double norm = A.normFactor(x, b);

    perf.initialResidual = A.normalisedResidual(x, b, norm);
    perf.finalResidual   = perf.initialResidual;

    while (perf.nIterations < maxIter_ && !converged(perf))
    {
        sweep(A, x, b);
        perf.finalResidual = A.normalisedResidual(x, b, norm);
        ++perf.nIterations;
    }

    perf.converged = converged(perf);
    return perf;
}