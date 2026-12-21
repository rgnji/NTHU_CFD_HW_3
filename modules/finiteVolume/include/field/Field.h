#ifndef Field_H
#define Field_H

#include "utility/Tensor.h"
#include "utility/pTraits.h"
#include <vector>


// Free operators
template<class Type>
class Field;

template<class Type>
Field<Type> operator+(Field<Type>, const Field<Type>&);

template<class Type>
Field<Type> operator+(const Field<Type>&, Field<Type>&&);

template<class Type>
Field<Type> operator-(Field<Type>, const Field<Type>&);

template<class Type>
Field<Type> operator-(const Field<Type>&, Field<Type>&&);

template<class Type>
Field<Type> operator*(Field<Type>, const double&);

template<class Type>
Field<Type> operator*(const double&, Field<Type>);

template<class Type>
requires (!std::is_same_v<Type, double>)
Field<Type> operator*(Field<Type>, const Field<double>&);

template<class Type>
Field<Type> operator*(const Field<double>&, Field<Type>);

template<class Type>
Field<Type> operator/(Field<Type>, const double&);

template<class Type>
Field<Type> operator/(const double&, Field<Type>);

inline Field<Tensor> operator*
(
    const Field<Vector>&, 
    const Field<Vector>&
);


// Class Definition
template<class Type>
class Field
{
    //- Element number
    int N_;

    //- 1D field object
    std::vector<Type> field_;


public:

    // Constructor

        //- Construct from size and initial value
        Field(int size, const Type& value = pTraits<Type>::zero);

        //- Construct from component
        Field(const std::vector<Type>& field);

        //- Default constructor
        Field();


    // Member functions

        //- Return the whole field
        const std::vector<Type>& field() const
        {
            return field_;
        }

        //- Allow editting
        std::vector<Type>& fieldList()
        {
            return field_;
        }
        
        //- Return total element number
        int size() const
        {
            return N_;
        }

        //- Setter
        void set(int N, const Type value);

        //- Getter
        Type get(int N) const;

        //- Determine field size
        void resize(int size);

        //- std::vector push_back
        void push_back(Type value);

        //- Return n-th component
        Field<double> component(int n) const;

        //- Multiply elements with -1
        void negate();


    // Member operators
    
        Type& operator[](const int& a);

        const Type& operator[](const int& a) const;

        Field& operator+=(const Field& field);

        Field& operator-=(const Field& field);

        Field& operator*=(const double s);

        Field& operator*=(const Field<double>&);

        Field& operator/=(const double s);

        Field& operator/=(const Field<double>&);

        //- For lvalue
        Field operator-() const &;

        //- For rvalue
        Field operator-() &&;
};


#include "field/Field.tpp"


#endif