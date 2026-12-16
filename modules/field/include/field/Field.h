#ifndef Field_H
#define Field_H

#include "utility/pTraits.h"
#include <cstddef>
#include <vector>
#include <functional>
#include <algorithm>


template<class Type>
class Field
{
    // Element number
    int N_;

    // 1D field object
    std::vector<Type> field_;


public:

    // Constructor

        //- Construct from field
        Field(const std::vector<Type>& field);

        //- Construct from size and initial value
        Field(int size, const Type& value = pTraits<Type>::zero);

        //- Copy constructor
        Field(const Field& field);

        //- Default constructor
        Field() = default;


    // Member functions

        // Return total element number
        int size() const;

        // Setter
        void set(int N, const Type value);

        // Getter
        Type get(int N) const;

        // Determine field size
        void resize(int size);

        // Return the whole field
        const std::vector<Type>& field() const
        {
            return field_;
        }

        // Allow editting
        std::vector<Type>& fieldList()
        {
            return field_;
        }

        //- Multiply field with -1
        Field& negate();


    // Member operators
    
        Type& operator[](const int& a)
        {
            return field_.at(a);
        }

        const Type& operator[](const int& a) const
        {
            return field_.at(a);
        }

        Field& operator+=(const Field& field)
        {
            const std::size_t n = field.size();
            const Type* __restrict__ pfield = field.field_.data();
            Type* __restrict__ pthis = field_.data();

            for (int i = 0; i < n; i++)
            {
                pthis[i] += pfield[i];
            }

            return *this;
        }

        Field& operator-=(const Field& field)
        {
            const std::size_t n = field.size();
            const Type* __restrict__ pfield = field.field_.data();
            Type* __restrict__ pthis = field_.data();

            for (int i = 0; i < n; i++)
            {
                pthis[i] -= pfield[i];
            }

            return *this;
        }


    // Global operators

        friend Field operator*
        (
            const double& s,
            const Field& field
        )
        {
            Field out = field;
            for(Type& x : out.field_)
            {
                x *= s;
            }
            return out;
        }
        friend Field operator*
        (
            const Field& field,
            const double& s
        )
        {
            Field out = field;
            for(Type& x : out.field_)
            {
                x *= s;
            }
            return out;
        }

        friend Field operator/
        (
            const Field& field,
            const double& s
        )
        {
            Field out = field;
            for(Type& x : out.field_)
            {
                x /= s;
            }
            return out;
        }

        friend Field operator+
        (
            const Field& A,
            const Field& B
        )
        {
            Field C(A);
            return C += B;
        }

        friend Field operator+
        (
            Field&& A,
            const Field& B
        )
        {
            return std::move(A += B);
        }

        friend Field operator+
        (
            const Field& A,
            Field&& B
        )
        {
            return std::move(B += A);
        }

        friend Field operator+
        (
            Field&& A,
            Field&& B
        )
        {
            return std::move(A += B);
        }

        friend Field operator-
        (
            const Field& A,
            const Field& B
        )
        {
            Field C(A);
            return C -= B;
        }

        friend Field operator-
        (
            Field&& A,
            const Field& B
        )
        {
            return std::move(A -= B);
        }

        friend Field operator-
        (
            const Field& A,
            Field&& B
        )
        {
            B -= A;
            std::transform
            (
                B.field_.begin(),
                B.field_.end(),
                B.field_.begin(),
                std::negation<Type>{}
            );
            return std::move(B);
        }

        friend Field operator-
        (
            Field&& A,
            Field&& B
        )
        {
            return std::move(A -= B);
        }
};


#include "field/Field.tpp"


#endif