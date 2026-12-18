#ifndef Field_H
#define Field_H

#include "utility/pTraits.h"
#include <vector>


// Forward declaration of friend operators
template<class Type>
class Field;

template<class Type>
Field<Type> operator*(const double& s, const Field<Type>& field);

template<class Type>
Field<Type> operator*(const Field<Type>& field, const double& s);

template<class Type>
Field<Type> operator/(const Field<Type>& field, const double& s);

template<class Type>
Field<Type> operator+(const Field<Type>& A, const Field<Type>& B);

template<class Type>
Field<Type> operator+(Field<Type>&& A, const Field<Type>& B);

template<class Type>
Field<Type> operator+(const Field<Type>& A, Field<Type>&& B);

template<class Type>
Field<Type> operator+(Field<Type>&& A, Field<Type>&& B);

template<class Type>
Field<Type> operator-(const Field<Type>& A, const Field<Type>& B);

template<class Type>
Field<Type> operator-(Field<Type>&& A, const Field<Type>& B);

template<class Type>
Field<Type> operator-(const Field<Type>& A, Field<Type>&& B);

template<class Type>
Field<Type> operator-(Field<Type>&& A, Field<Type>&& B);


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

        //- Copy constructor
        Field(const Field& field);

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
        Field component(int n);


    // Member operators
    
        Type& operator[](const int& a);

        const Type& operator[](const int& a) const;

        Field& operator+=(const Field& field);

        Field& operator-=(const Field& field);

        Field& operator*=(const double s);

        //- For lvalue
        Field operator-() const &;

        //- For rvalue
        Field operator-() &&;


    // Friend operators

        friend Field operator*(const double& s,const Field& field);

        friend Field operator*(const Field& field,const double& s);

        friend Field operator/(const Field& field,const double& s);

        friend Field operator+(const Field& A, const Field& B);

        friend Field operator+(Field&& A, const Field& B);

        friend Field operator+(const Field& A, Field&& B);
        
        friend Field operator+(Field&& A, Field&& B);
        
        friend Field operator-(const Field& A, const Field& B);

        friend Field operator-(Field&& A, const Field& B);
        
        friend Field operator-(const Field& A, Field&& B);

        friend Field operator-(Field&& A, Field&& B);
};


#include "field/Field.tpp"


#endif