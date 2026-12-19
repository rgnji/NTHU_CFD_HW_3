#ifndef fvMatrix_H
#define fvMatrix_H

#include "linearSolver/linearSolver.h"
#include "matrix/lduMatrix.h"
#include "field/Field.h"


class orthoSquareMesh;

class Dictionary;

template<class Type>
class volField;


// Forward declaration of friend operators
template<class Type>
class fvMatrix;

template<class Type>
fvMatrix<Type> operator+(fvMatrix<Type>, const fvMatrix<Type>&);

template<class Type>
fvMatrix<Type> operator-(fvMatrix<Type>, const fvMatrix<Type>&);

template<class Type>
fvMatrix<Type> operator==(fvMatrix<Type>, const volField<Type>&);


// Class Definition
template<class Type>
class fvMatrix
:
    public lduMatrix
{
    // Private Data

        //- Field reference
        volField<Type>& psi_;

        //- Coefficients for boundary cells
        Field<Field<Type>> internalCoeffs_;

        //- Coefficients for boundary faces
        Field<Field<Type>> boundaryCoeffs_;

        //- Right-hand side without boundary contribution
        Field<Type> source_;

        //- Internal diagnal copy
        Field<Type> copyDiag_;

    
    // Private Member Functions

        //- Store the diagnal of the internal contribution
        void saveDiag();

        //- Add the n-th component of boundary contribution to the diagnal
        void correctCmpt(int n);

        //- Return the n-th component of the source
        Field<Type> sourceCmpt(int n) const;


public:

    // Constructor

        //- Construct from volField
        fvMatrix(volField<Type>& psi);

        //- Construct from components
        fvMatrix
        (
            const lduMatrix& matrix,
            volField<Type>& psi,
            const Field<Field<Type>>& internalCoeffs,
            const Field<Field<Type>>& boundaryCoeffs,
            const Field<Type>& source
        );

        //- Copy constructor
        fvMatrix(const fvMatrix& matrix) = default;

        //- Move constructor
        fvMatrix(fvMatrix&& matrix) = default;
        

    // Member Functions

        // Return field
        const volField<Type>& psi() const
        {
            return psi_;
        }

        //- Constant reference of internalCoeffs
        const Field<Field<Type>>& internalCoeffs() const
        {
            return internalCoeffs_;
        }

        //- Editable reference
        Field<Field<Type>>& internalCoeffsList()
        {
            return internalCoeffs_;
        }

        //- Constant reference of boundaryCoeffs
        const Field<Field<Type>>& boundaryCoeffs() const
        {
            return boundaryCoeffs_;
        }

        //- Editable reference
        Field<Field<Type>>& boundaryCoeffsList()
        {
            return boundaryCoeffs_;
        }

        //- Constant reference of source
        const Field<Type>& source() const
        {
            return source_;
        }

        //- Editable reference
        Field<Type>& sourceList()
        {
            return source_;
        }

        //- Reset the right-hand side (boundary coefficients are kept)
        void clearSource();

        //- Solve matrix
        linearSolver::SolverPerformance solve();

        //- Matrix relaxation (no boundary contribution)
        void relax();

        //- diag plus average boundary contribution
        Field<double> A() const;

        //- Off diagnal + source + boundary contribution
        Field<Type> H() const;


    // Member Operators

        fvMatrix& operator+=(const fvMatrix& B);

        fvMatrix& operator-=(const fvMatrix& B);

        fvMatrix& operator*=(const double& s);

        fvMatrix operator-() const &;

        fvMatrix operator-() &&;


    // Friend Operators

        //- If the first argument is rvalue, std::move() is used
        friend fvMatrix operator+(fvMatrix A, const fvMatrix& B);

        friend fvMatrix operator-(fvMatrix A, const fvMatrix& B);

        friend fvMatrix operator==(fvMatrix A, const volField<Type>& su);
};


#include "matrix/fvMatrix.tpp"


#endif