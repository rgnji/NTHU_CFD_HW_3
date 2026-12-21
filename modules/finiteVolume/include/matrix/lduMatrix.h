/*
f         :  0  1  2  3  4  5  6
lowerAddr :  0  0  1  1  2  3  4
upperAddr :  1  3  2  4  5  4  5
upper     : ...
lower     : ...

losortAddr  :  0  2  1  3  5  4  6     ← arrange f according to upperAddr
losortStart :  0  0  1  2  3  5  7
*/


#ifndef lduMatrix_H
#define lduMatrix_H

#include "field/Field.h"
#include <vector>
#include <span>


class orthoSquareMesh;


// Forward declaration of friend operators
class lduMatrix;

lduMatrix operator+(const lduMatrix& A, const lduMatrix& B);

lduMatrix operator+(lduMatrix&& A, const lduMatrix& B);

lduMatrix operator+(const lduMatrix& A, lduMatrix&& B);

lduMatrix operator+(lduMatrix&& A, lduMatrix&& B);

lduMatrix operator-(const lduMatrix& A, const lduMatrix& B);

lduMatrix operator-(lduMatrix&& A, const lduMatrix& B);

lduMatrix operator-(const lduMatrix& A, lduMatrix&& B);

lduMatrix operator-(lduMatrix&& A, lduMatrix&& B);


class lduMatrix
{
    // Private data

        // Coefficients

            //- Diagonal
            Field<double> diag_;

            //- Lower triangle
            Field<double> lower_;

            //- Upper triangle
            Field<double> upper_;

        // Internal pairs

            //- Lower triangle addressing
            const std::vector<int>& owner_;

            //- Upper triangle addressing
            const std::vector<int>& neighbor_;

            //- Row pointer in CSR format for upper triangle
            std::vector<int> ownerStart_;

            //- List of face index when pairs are sorted based on neighbor
            std::vector<int> losortAddr_;

            //- Row pointer in CSR format for lower triangle
            std::vector<int> losortStart_;


    // Private Member Functions

        //- Build the addressing from field
        void buildLduAddressing();


public:

    // Constructor

        //- Construct from mesh
        lduMatrix(const orthoSquareMesh& mesh);

        //- Construct from components
        lduMatrix
        (
            const Field<double>& diag,
            const Field<double>& lower,
            const Field<double>& upper,
            const std::vector<int>& owner,
            const std::vector<int>& neighbor,
            const std::vector<int>& ownerStart,
            const std::vector<int>& losortAddr,
            const std::vector<int>& losortStart
        );


    // Member functions

        // Return coefficients
        const Field<double>& diag() const
        {
            return diag_;
        }
        Field<double>& diagList()
        {
            return diag_;
        }
        const Field<double>& lower() const
        {
            return lower_;
        }
        Field<double>& lowerList()
        {
            return lower_;
        }
        const Field<double>& upper() const
        {
            return upper_;
        }
        Field<double>& upperList()
        {
            return upper_;
        }

        // Return addressing
        std::span<const int> lowerAddr() const
        {
            return std::span<const int>(owner_.data(), neighbor_.size());
        }
        const std::vector<int>& upperAddr() const
        {
            return neighbor_;
        }
        const std::vector<int>& losortAddr() const
        {
            return losortAddr_;
        }

        // Return start
        const std::vector<int>& ownerStart() const
        {
            return ownerStart_;
        }
        const std::vector<int>& losortStart() const
        {
            return losortStart_;
        }

        // Calculate residual
        std::vector<double> residual
        (
            const std::vector<double>& x,
            const std::vector<double>& b
        ) const;
        double residualNorm
        (
            const std::vector<double>& x,
            const std::vector<double>& b
        ) const;

        //- Normalisation factor of the residual (OpenFOAM definition)
        //      n = sum(|A x - A xRef| + |b - A xRef|) + small
        //  where xRef is a uniform field equal to the average of x
        double normFactor
        (
            const std::vector<double>& x,
            const std::vector<double>& b
        ) const;

        //- Scaled residual sum(|b - A x|) / normFactor
        double normalisedResidual
        (
            const std::vector<double>& x,
            const std::vector<double>& b,
            double normFactor
        ) const;

        //- Multiply all the coefficients with -1
        //lduMatrix& negate();


    // Member Operators

        lduMatrix& operator+=(const lduMatrix& B);

        lduMatrix& operator-=(const lduMatrix& B);

        lduMatrix& operator*=(const double& s);

        lduMatrix operator-() const &;

        lduMatrix operator-() &&;

    
    // Friend Operators

        //- lvalue + lvalue
        friend lduMatrix operator+(const lduMatrix& A, const lduMatrix& B);

        //- rvalue + lvalue
        friend lduMatrix operator+(lduMatrix&& A, const lduMatrix& B);

        //- lvalue + rvalue
        friend lduMatrix operator+(const lduMatrix& A, lduMatrix&& B);

        //- rvalue + rvalue
        friend lduMatrix operator+(lduMatrix&& A, lduMatrix&& B);

        friend lduMatrix operator-(const lduMatrix& A, const lduMatrix& B);

        friend lduMatrix operator-(lduMatrix&& A, const lduMatrix& B);

        friend lduMatrix operator-(const lduMatrix& A, lduMatrix&& B);

        friend lduMatrix operator-(lduMatrix&& A, lduMatrix&& B);
};


#endif