#ifndef fvMatrix_H
#define fvMatrix_H

#include "lduMatrix.h"
#include "utility/pTraits.h"
#include <vector>


class orthoSquareMesh;

class Dictionary;

template<class Type>
class Field;

template<class Type>
class volField;


template<class Type>
class fvMatrix
:
    public lduMatrix
{
    // Private Data

        // Field reference
        volField<Type>& psi_;

        // Coefficients for boundary cells
        std::vector<Field<Type>> internalCoeffs_;

        // Coefficients for boundary faces
        std::vector<Field<Type>> boundaryCoeffs_;

        // Right-hand side without boundary contribution
        Field<Type> source_;


public:

    // Constructor

        // Allow manipulation of psi
        fvMatrix(volField<Type>& psi);

        // Copy constructor
        fvMatrix(fvMatrix& matrix);
        

    // Member Functions

        // Return field
        const volField<Type>& psi() const
        {
            return psi_;
        }

        // Build internal coefficients
        void buildInternalCoeffs(int patch, int face, Type coeff);

        // Build boundary coefficients
        void buildBoundaryCoeffs(int patch, int face, Type coeff);

        // Add a value to the right-hand side of one cell
        void addSource(int cell, const Type& value);

        // Reset the right-hand side (boundary coefficients are kept)
        void clearSource();

        // Add boundary contribution to the lduMatrix
        fvMatrix correct();

        // Return n-th component of the source
        const std::vector<double>& component(int n) const;
};


#include "fvMatrix.tpp"


#endif