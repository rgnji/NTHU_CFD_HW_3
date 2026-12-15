#ifndef Field_H
#define Field_H

#include "utility/pTraits.h"
#include <vector>


template<class Type>
class Field
{
    // Element number
    int N_;

    // 1D field object
    std::vector<Type> field_;


public:

    // Constructor

        // Construct from field
        Field(const std::vector<Type>& field);

        // Construct from size and initial value
        Field(int size, const Type& value = pTraits<Type>::zero);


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


    // Member operators
    
        Type& operator[](const int& a)
        {
            return field_.at(a);
        }

        const Type& operator[](const int& a) const
        {
            return field_.at(a);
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
};


#include "field/Field.tpp"


#endif