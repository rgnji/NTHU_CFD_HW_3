#ifndef fvMatrix_H
#define fvMatrix_H

#include "matrix/lduMatrix.h"
#include <vector>


class orthoSquareMesh;

class Dictionary;

template<class Type>
class Field;

template<class Type>
class volField;


// Forward declaration of friend operators
template<class Type>
class fvMatrix;

template<class Type>
fvMatrix<Type> operator+
(
    const fvMatrix<Type>& A,
    const fvMatrix<Type>& B
);

template<class Type>
fvMatrix<Type> operator+
(
    fvMatrix<Type>&& A,
    const fvMatrix<Type>& B
);

template<class Type>
fvMatrix<Type> operator+
(
    const fvMatrix<Type>& A,
    fvMatrix<Type>&& B
);

template<class Type>
fvMatrix<Type> operator+
(
    fvMatrix<Type>&& A,
    fvMatrix<Type>&& B
);

template<class Type>
fvMatrix<Type> operator-
(
    const fvMatrix<Type>& A,
    const fvMatrix<Type>& B
);

template<class Type>
fvMatrix<Type> operator-
(
    fvMatrix<Type>&& A,
    const fvMatrix<Type>& B
);

template<class Type>
fvMatrix<Type> operator-
(
    const fvMatrix<Type>& A,
    fvMatrix<Type>&& B
);

template<class Type>
fvMatrix<Type> operator-
(
    fvMatrix<Type>&& A,
    fvMatrix<Type>&& B
);


template<class Type>
class fvMatrix
:
    public lduMatrix
{
    // Private Data

        //- Field reference
        volField<Type>& psi_;

        //- Coefficients for boundary cells
        std::vector<Field<Type>> internalCoeffs_;

        //- Coefficients for boundary faces
        std::vector<Field<Type>> boundaryCoeffs_;

        //- Right-hand side without boundary contribution
        Field<Type> source_;

        //- Internal diagnal copy
        std::vector<Type> copyDiag_;


public:

    // Constructor

        // Allow manipulation of psi
        fvMatrix(volField<Type>& psi);

        // Copy constructor
        fvMatrix(fvMatrix& matrix, bool copy = true);
        

    // Member Functions

        // Return field
        const volField<Type>& psi() const
        {
            return psi_;
        }

        //- Constant reference of internalCoeffs
        const std::vector<Field<Type>>& internalCoeffs() const
        {
            return internalCoeffs_;
        }

        //- Editable reference
        std::vector<Field<Type>>& internalCoeffsList()
        {
            return internalCoeffs_;
        }

        //- Constant reference of boundaryCoeffs
        const std::vector<Field<Type>>& boundaryCoeffs() const
        {
            return boundaryCoeffs_;
        }

        //- Editable reference
        std::vector<Field<Type>>& boundaryCoeffsList()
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

        //- Store the diagnal of the internal contribution
        void saveDiag();

        //- Add the n-th component of boundary contribution to the diagnal
        void correctCmpt(int n);

        //- Return the n-th component of the source
        Field<Type> sourceCmpt(int n) const;

        //- Multiply all the coefficients with -1
        fvMatrix& negate();


    // Member Operators

        fvMatrix& operator+=(const fvMatrix& B);

        fvMatrix& operator-=(const fvMatrix& B);


    // Friend Operators

        //- lvalue + lvalue
        friend fvMatrix operator+
        (
            const fvMatrix& A,
            const fvMatrix& B
        );

        //- rvalue + lvalue
        friend fvMatrix operator+
        (
            fvMatrix&& A,
            const fvMatrix& B
        );

        //- lvalue + rvalue
        friend fvMatrix operator+
        (
            const fvMatrix& A,
            fvMatrix&& B
        );

        //- rvalue + rvalue
        friend fvMatrix operator+
        (
            fvMatrix&& A,
            fvMatrix&& B
        );

        friend fvMatrix operator-
        (
            const fvMatrix& A,
            const fvMatrix& B
        );

        friend fvMatrix operator-
        (
            fvMatrix&& A,
            const fvMatrix& B
        );

        friend fvMatrix operator-
        (
            const fvMatrix& A,
            fvMatrix&& B
        );

        friend fvMatrix operator-
        (
            fvMatrix&& A,
            fvMatrix&& B
        );
};


#include "matrix/fvMatrix.tpp"


#endif