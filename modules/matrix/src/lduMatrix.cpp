#include "matrix/lduMatrix.h"
#include "utility/orthoSquareMesh.h"
#include <cmath>
#include <cstddef>
#include <functional>
#include <numeric>
#include <algorithm>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

lduMatrix::lduMatrix(const orthoSquareMesh& mesh)
:
	diag_(mesh.nCells(), 0.0),
	lower_(mesh.nInternalFaces(), 0.0),
	upper_(mesh.nInternalFaces(), 0.0),
	owner_(mesh.owner()),
	neighbor_(mesh.neighbor()),
	ownerStart_(mesh.nCells()+1, 0),
	losortStart_(mesh.nCells()+1, 0)
{
	losortAddr_.reserve(mesh.nInternalFaces());

	buildLduAddressing();
}


lduMatrix::lduMatrix(const lduMatrix& matrix, bool copy)
:
	owner_(matrix.owner_),
	neighbor_(matrix.neighbor_),
	ownerStart_(matrix.ownerStart_),
	losortAddr_(matrix.losortAddr_),
	losortStart_(matrix.losortStart_)
{
	if (copy)
	{
		diag_ = matrix.diag_;
		lower_ = matrix.lower_;
		upper_ = matrix.upper_;
	}
}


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


template<class T>
void lduMatrix::addInPlace
(
	std::vector<T> &A, 
	const std::vector<T> &B
)
{
	if (A.empty())
	{
		A = B;
		return;
	}
	if (B.empty()) return;

	const std::size_t n = B.size();
	double* __restrict__ pA = A.data();
	const double* __restrict__ pB = B.data();

	for (std::size_t i = 0; i < n; i++)
	{
		A[i] += B[i];
	}
}


template<class T>
void lduMatrix::subInPlace
(
	std::vector<T> &A, 
	const std::vector<T> &B
)
{
	if (A.empty())
	{
		A.reserve(B.size());
		std::transform
		(
			B.begin(),
			B.end(),
			A.begin(),
			std::negate<double>{}
		);
		return;
	}
	if (B.empty()) return;

	const std::size_t n = B.size();
	double* __restrict__ pA = A.data();
	const double* __restrict__ pB = B.data();

	for (std::size_t i = 0; i < n; i++)
	{
		A[i] -= B[i];
	}
}


template<class T>
std::vector<T> lduMatrix::addNew
(
	const std::vector<T> &A, 
	const std::vector<T> &B
)
{
	if (A.empty()) return B;
	if (B.empty()) return A;

	const std::size_t n = A.size();
	std::vector<double> C;
	C.resize(n);

	const double* __restrict__ pA = A.data();
	const double* __restrict__ pB = B.data();
	double* __restrict__ pC = C.data();

	for (std::size_t i = 0; i < n; i++)
	{
		pC[i] = pA[i] + pB[i];
	}
	return C;
}


template<class T>
std::vector<T> lduMatrix::subNew
(
	const std::vector<T> &A, 
	const std::vector<T> &B
)
{
	if (A.empty())
	{
		std::vector<double> C;
		C.reserve(B.size());
		std::transform
		(
			B.begin(),
			B.end(),
			C.begin(),
			std::negate<double>{}
		);
		return C;
	}
	if (B.empty()) return A;

	const std::size_t n = A.size();
	std::vector<double> C;
	C.resize(n);

	const double* __restrict__ pA = A.data();
	const double* __restrict__ pB = B.data();
	double* __restrict__ pC = C.data();

	for (std::size_t i = 0; i < n; i++)
	{
		pC[i] = pA[i] - pB[i];
	}
	return C;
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


lduMatrix& lduMatrix::negate()
{
	std::transform
	(
		this->diag_.begin(), 
		this->diag_.end(), 
		this->diag_.begin(),
		std::negate<double>{}
	);
	std::transform
	(
		this->lower_.begin(), 
		this->lower_.end(), 
		this->lower_.begin(),
		std::negate<double>{}
	);
	std::transform
	(
		this->upper_.begin(), 
		this->upper_.end(), 
		this->upper_.begin(),
		std::negate<double>{}
	);

	return *this;
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

lduMatrix& lduMatrix::operator+=(const lduMatrix &B)
{
	addInPlace<double>(diag_, B.diag_);
	addInPlace<double>(lower_, B.lower_);
	addInPlace<double>(upper_, B.upper_);

	return *this;
}


lduMatrix& lduMatrix::operator-=(const lduMatrix &B)
{
	subInPlace<double>(diag_, B.diag_);
	subInPlace<double>(lower_, B.lower_);
	subInPlace<double>(upper_, B.upper_);

	return *this;
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

lduMatrix operator+
(
	const lduMatrix& A,
    const lduMatrix& B
)
{
	lduMatrix C(A, false);

	C.diag_ = lduMatrix::addNew<double>(A.diag_, B.diag_);
	C.lower_ = lduMatrix::addNew<double>(A.lower_, B.lower_);
	C.upper_ = lduMatrix::addNew<double>(A.upper_, B.upper_);

	return C;
}


lduMatrix operator+
(
	lduMatrix&& A,
    const lduMatrix& B
)
{
	A += B;
	return std::move(A);
}


lduMatrix operator+
(
	const lduMatrix& A,
    lduMatrix&& B
)
{
	B += A;
	return std::move(B);
}


lduMatrix operator+
(
	lduMatrix&& A,
    lduMatrix&& B
)
{
	A += B;
	return std::move(A);
}


lduMatrix operator-
(
	const lduMatrix& A,
    const lduMatrix& B
)
{
	lduMatrix C(A, false);

	C.diag_ = lduMatrix::subNew<double>(A.diag_, B.diag_);
	C.lower_ = lduMatrix::subNew<double>(A.lower_, B.lower_);
	C.upper_ = lduMatrix::subNew<double>(A.upper_, B.upper_);

	return C;
}


lduMatrix operator-
(
	lduMatrix&& A,
    const lduMatrix& B
)
{
	A -= B;
	return std::move(A);
}


lduMatrix operator-
(
	const lduMatrix& A,
    lduMatrix&& B
)
{
	B -= A;
	return std::move(B.negate());
}


lduMatrix operator-
(
	lduMatrix&& A,
    lduMatrix&& B
)
{
	A -= B;
	return std::move(A);
}