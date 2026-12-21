#include "matrix/lduMatrix.h"
#include "utility/orthoSquareMesh.h"
#include <cmath>
#include <numeric>
#include <algorithm>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

lduMatrix::lduMatrix(const orthoSquareMesh& mesh)
:
	diag_(mesh.nCells()),
	lower_(mesh.nInternalFaces()),
	upper_(mesh.nInternalFaces()),
	owner_(mesh.owner().field()),
	neighbor_(mesh.neighbor().field()),
	ownerStart_(mesh.nCells()+1, 0),
	losortStart_(mesh.nCells()+1, 0)
{
	losortAddr_.resize(mesh.nInternalFaces());

	buildLduAddressing();
}


lduMatrix::lduMatrix
(
	const Field<double>& diag,
	const Field<double>& lower,
	const Field<double>& upper,
	const std::vector<int>& owner,
	const std::vector<int>& neighbor,
	const std::vector<int>& ownerStart,
	const std::vector<int>& losortAddr,
	const std::vector<int>& losortStart
)
:
	diag_(diag),
	lower_(lower),
	upper_(upper),
	owner_(owner),
	neighbor_(neighbor),
	ownerStart_(ownerStart),
	losortAddr_(losortAddr),
	losortStart_(losortStart)
{}


// * * * * * * * * * * * * * Private Member Functions * * * * * * * * * * * *//

void lduMatrix::buildLduAddressing()
{
	auto lowerAddr = std::span<const int>(owner_.data(), neighbor_.size());
	const auto& upperAddr = neighbor_;

	// Collect owners
	for (int k : lowerAddr)
	{
		ownerStart_[k + 1]++;
	}

	// prefix sum
	for (int k=0; k<ownerStart_.size()-1; k++)
	{
		ownerStart_[k + 1] += ownerStart_[k];
	}

	// The original index of upperAddr_ if couplings is sorted according to .second()
	std::iota(losortAddr_.begin(), losortAddr_.end(), 0);
	std::stable_sort(losortAddr_.begin(), losortAddr_.end(), [upperAddr](int i1, int i2) {
		return upperAddr[i1] < upperAddr[i2];
	});

	// Count how many times a cell appears to be the neighbor
	for (int k : upperAddr)
	{
		losortStart_[k + 1]++;
	}

	// prefix sum
	for (int k=0; k<losortStart_.size()-1; k++)
	{
		losortStart_[k + 1] += losortStart_[k];
	}
}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

std::vector<double> lduMatrix::residual
(
	const std::vector<double>& x,
    const std::vector<double>& b
) const
{
	auto l = lowerAddr();
    const auto& u = upperAddr();
    const int nCells = static_cast<int>(x.size());
    const int nPairs = static_cast<int>(l.size());

    std::vector<double> r(nCells);

	for (int P = 0; P < nCells; ++P)
        r[P] = b[P] - diag_[P] * x[P];

    for (int f = 0; f < nPairs; ++f)
    {
        r[l[f]] -= upper_[f] * x[u[f]];
        r[u[f]] -= lower_[f] * x[l[f]];
    }

	return r;
}


double lduMatrix::residualNorm
(
	const std::vector<double>& x,
    const std::vector<double>& b
) const
{
	auto r = residual(x, b);

	double sum = 0.0;
	for (double v : r) sum += v * v;

	return std::sqrt(sum / static_cast<double>(r.size()));
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

lduMatrix& lduMatrix::operator+=(const lduMatrix &B)
{
	diag_ += B.diag_;
	lower_ += B.lower_;
	upper_ += B.upper_;

	return *this;
}


lduMatrix& lduMatrix::operator-=(const lduMatrix &B)
{
	diag_ -= B.diag_;
	lower_ -= B.lower_;
	upper_ -= B.upper_;

	return *this;
}


lduMatrix& lduMatrix::operator*=(const double& s)
{
	diag_ *= s;
	lower_ *= s;
	upper_ *= s;

	return *this;
}


lduMatrix lduMatrix::operator-() const &
{
	return lduMatrix
	(
		- this->diag_,
		- this->lower_,
		- this->upper_,
		this->owner_,
		this->neighbor_,
		this->ownerStart_,
		this->losortAddr_,
		this->losortStart_
	);
}


lduMatrix lduMatrix::operator-() &&
{
	this->diag_ *= -1;
	this->lower_ *= -1;
	this->upper_ *= -1;

	return std::move(*this);
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

lduMatrix operator+(const lduMatrix& A, const lduMatrix& B)
{
	return lduMatrix
	(
		A.diag_ + B.diag_,
		A.lower_ + B.lower_,
		A.upper_ + B.upper_,
		A.owner_,
		A.neighbor_,
		A.ownerStart_,
		A.losortAddr_,
		A.losortStart_
	);
}


lduMatrix operator+(lduMatrix&& A, const lduMatrix& B)
{
	return std::move(A += B);
}


lduMatrix operator+(const lduMatrix& A, lduMatrix&& B)
{
	return std::move(B += A);
}


lduMatrix operator+(lduMatrix&& A, lduMatrix&& B)
{
	return std::move(A += B);
}


lduMatrix operator-(const lduMatrix& A, const lduMatrix& B)
{
	return lduMatrix
	(
		A.diag_ - B.diag_,
		A.lower_ - B.lower_,
		A.upper_ - B.upper_,
		A.owner_,
		A.neighbor_,
		A.ownerStart_,
		A.losortAddr_,
		A.losortStart_
	);
}


lduMatrix operator-(lduMatrix&& A, const lduMatrix& B)
{
	return std::move(A -= B);
}


lduMatrix operator-(const lduMatrix& A, lduMatrix&& B)
{
	B.diag_ = A.diag_ - B.diag_;
	B.lower_ = A.lower_ - B.lower_;
	B.upper_ = A.upper_ - B.upper_;

	return std::move(B);
}


lduMatrix operator-(lduMatrix&& A, lduMatrix&& B)
{
	return std::move(A -= B);
}


double lduMatrix::normFactor
(
    const std::vector<double>& x,
    const std::vector<double>& b
) const
{
    const int nCells = static_cast<int>(x.size());
    const auto l = lowerAddr();
    const auto& u = upperAddr();
    const int nPairs = static_cast<int>(l.size());

    // Average of x
    double xRef = 0.0;
    for (double v : x) xRef += v;
    xRef /= nCells;

    // A x = b - r
    const std::vector<double> r = residual(x, b);

    // A xRef = (row sum of A) * xRef
    std::vector<double> rowSum(diag_.field());
    for (int f = 0; f < nPairs; ++f)
    {
        rowSum[l[f]] += upper_[f];
        rowSum[u[f]] += lower_[f];
    }

    double n = 0.0;
    for (int P = 0; P < nCells; ++P)
    {
        const double Ax = b[P] - r[P];
        const double AxRef = rowSum[P] * xRef;
        n += std::abs(Ax - AxRef) + std::abs(b[P] - AxRef);
    }

    return n + 1e-20;
}


double lduMatrix::normalisedResidual
(
    const std::vector<double>& x,
    const std::vector<double>& b,
    double normFactor
) const
{
    double sum = 0.0;
    for (double v : residual(x, b)) sum += std::abs(v);

    return sum / normFactor;
}
