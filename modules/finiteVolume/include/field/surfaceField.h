#ifndef surfaceField_H
#define surfaceField_H

#include "field/Field.h"
#include "utility/orthoSquareMesh.h"
#include <type_traits>
#include <vector>


// Free operators
template<class Type>
class surfaceField;

template<class Type>
surfaceField<Type> operator+
(
    surfaceField<Type>, 
    const surfaceField<Type>&
);

template<class Type>
surfaceField<Type> operator+
(
    const surfaceField<Type>&, 
    surfaceField<Type>&&
);

template<class Type>
surfaceField<Type> operator-
(
    surfaceField<Type>, 
    const surfaceField<Type>&
);

template<class Type>
surfaceField<Type> operator-
(
    const surfaceField<Type>&, 
    surfaceField<Type>&&
);

template<class Type>
surfaceField<Type> operator*
(
    surfaceField<Type>,
    double
);

template<class Type>
surfaceField<Type> operator*
(
    double,
    surfaceField<Type>
);

template<class Type>
requires (!std::is_same_v<Type, double>)
surfaceField<Type> operator*
(
    surfaceField<Type>,
    const surfaceField<double>&
);

template<class Type>
surfaceField<Type> operator*
(
    const surfaceField<double>&,
    surfaceField<Type>
);

template<class Type>
surfaceField<Type> operator/
(
    surfaceField<Type>,
    double
);

template<class Type>
surfaceField<Type> operator/
(
    surfaceField<Type>,
    const surfaceField<double>&
);


// Class Definition
template<class Type>
class surfaceField
:
    public Field<Type>
{
    // Private Data

        //- Mesh reference
        const orthoSquareMesh& mesh_;


public:

    // Constructor

        //- Construct from mesh
        surfaceField(const orthoSquareMesh& mesh);

        //- Construct from mesh and initial value
        surfaceField(const orthoSquareMesh& mesh, Type value);

        //- Construct from mesh and field
        surfaceField
        (
            const orthoSquareMesh& mesh, 
            const std::vector<Type>& field
        );

        //- Construct from Field
        surfaceField
        (
            const orthoSquareMesh& mesh,
            const Field<Type>& field
        );

        //- Copy constructor
        surfaceField(const surfaceField&) = default;

        //- Move constructor
        surfaceField(surfaceField&&) noexcept = default;


    // Member Functions

        //- Return mesh object
        const orthoSquareMesh& mesh() const
        {
            return mesh_;
        }


    // Member operators
    
        Type& operator[](const int& a);

        const Type& operator[](const int& a) const;

        surfaceField& operator=(const surfaceField& sf);

        surfaceField& operator=(surfaceField&& sf) noexcept;

        surfaceField& operator+=(const surfaceField&);

        surfaceField& operator-=(const surfaceField&);

        surfaceField& operator*=(const double&);

        surfaceField& operator*=(const surfaceField<double>&);

        surfaceField& operator/=(const double&);

        surfaceField& operator/=(const surfaceField<double>&);

        surfaceField operator-() const &;

        surfaceField operator-() &&;
};


// Global operator overload

    // Inner product of two Vector surfaceField
    inline surfaceField<double> operator&
    (
        const surfaceField<Vector>& a,
        const surfaceField<Vector>& b
    )
    {
        surfaceField<double> result(a.mesh(), 0.0);

        for (int f=0; f<a.mesh().nFaces(); f++)
            result.set(f, a.get(f) & b.get(f));

        return result;
    }


#include "field/surfaceField.tpp"


#endif