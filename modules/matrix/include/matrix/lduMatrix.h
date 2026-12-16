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

#include <vector>
#include <span>


class orthoSquareMesh;


// Forward declaration of friend operators
class lduMatrix;

lduMatrix operator+
(
    const lduMatrix& A,
    const lduMatrix& B
);

lduMatrix operator+
(
    lduMatrix&& A,
    const lduMatrix& B
);

lduMatrix operator+
(
    const lduMatrix& A,
    lduMatrix&& B
);

lduMatrix operator+
(
    lduMatrix&& A,
    lduMatrix&& B
);

lduMatrix operator-
(
    const lduMatrix& A,
    const lduMatrix& B
);

lduMatrix operator-
(
    lduMatrix&& A,
    const lduMatrix& B
);

lduMatrix operator-
(
    const lduMatrix& A,
    lduMatrix&& B
);

lduMatrix operator-
(
    lduMatrix&& A,
    lduMatrix&& B
);


class lduMatrix
{
    // Private data

        // Coefficients

            //- Diagonal
            std::vector<double> diag_;

            //- Lower triangle
            std::vector<double> lower_;

            //- Upper triangle
            std::vector<double> upper_;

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


protected:

    // Protected Member Functions

        //- Add two vector in place
        template<class T>
        static void addInPlace
        (
            std::vector<T>& A,
            const std::vector<T>& B
        );

        //- Subtract two vector in place
        template<class T>
        static void subInPlace
        (
            std::vector<T>& A,
            const std::vector<T>& B
        );

        //- Add two vectors and return a new vector, avoiding pre-reset cost
        template<class T>
        static std::vector<T> addNew
        (
            const std::vector<T>& A,
            const std::vector<T>& B
        );

        //- Subtract two vectors and return a new vector, avoiding pre-reset cost
        template<class T>
        static std::vector<T> subNew
        (
            const std::vector<T>& A,
            const std::vector<T>& B
        );
   

public:

    // Constructor

        //- Construct from field
        lduMatrix(const orthoSquareMesh& mesh);

        //- Copy constructor (copy = false to create an empty object)
        lduMatrix(const lduMatrix& matrix, bool copy = true);


    // Member functions

        // Return coefficients
        const std::vector<double>& diag() const
        {
            return diag_;
        }
        std::vector<double>& diagList()
        {
            return diag_;
        }
        const std::vector<double>& lower() const
        {
            return lower_;
        }
        std::vector<double>& lowerList()
        {
            return lower_;
        }
        const std::vector<double>& upper() const
        {
            return upper_;
        }
        std::vector<double>& upperList()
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

        //- Multiply all the coefficients with -1
        lduMatrix& negate();


    // Member Operators

        lduMatrix& operator+=(const lduMatrix& B);

        lduMatrix& operator-=(const lduMatrix& B);

    
    // Friend Operators

        //- lvalue + lvalue
        friend lduMatrix operator+
        (
            const lduMatrix& A,
            const lduMatrix& B
        );

        //- rvalue + lvalue
        friend lduMatrix operator+
        (
            lduMatrix&& A,
            const lduMatrix& B
        );

        //- lvalue + rvalue
        friend lduMatrix operator+
        (
            const lduMatrix& A,
            lduMatrix&& B
        );

        //- rvalue + rvalue
        friend lduMatrix operator+
        (
            lduMatrix&& A,
            lduMatrix&& B
        );

        friend lduMatrix operator-
        (
            const lduMatrix& A,
            const lduMatrix& B
        );

        friend lduMatrix operator-
        (
            lduMatrix&& A,
            const lduMatrix& B
        );

        friend lduMatrix operator-
        (
            const lduMatrix& A,
            lduMatrix&& B
        );

        friend lduMatrix operator-
        (
            lduMatrix&& A,
            lduMatrix&& B
        );
};


#endif