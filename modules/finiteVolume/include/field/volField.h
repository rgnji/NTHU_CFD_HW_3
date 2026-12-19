#ifndef volField_H
#define volField_H

#include "field/Field.h"
#include "utility/pTraits.h"
#include <string>
#include <memory>


class Dictionary;

class orthoSquareMesh;

template<class Type>
class PatchField;

template<class Type>
class volField;


// Forward declaration of friend operators
template<class Type>
volField<Type> operator+
(
    volField<Type>,
    const volField<Type>&
);

template<class Type>
volField<Type> operator+
(
    const volField<Type>&,
    volField<Type>&&
);

template<class Type>
volField<typename pTraits<Type>::product> operator*
(
    volField<Type>,
    const volField<Type>&
);

template<class Type>
volField<Type> operator*
(
    const volField<double>&,
    volField<Type>
);

template<class Type>
volField<Type> operator*
(
    volField<Type>,
    const volField<double>&
);


template<class Type>
class volField
:
    public Field<Type>
{
    // Private data

        //- Field name
        std::string name_;

        //- Reference to mesh
        const orthoSquareMesh& mesh_;

        //- Patch field list
        Field<std::unique_ptr<PatchField<Type>>> boundary_;

        //- Old flow field (for pressure and time relaxation)
        std::unique_ptr<volField> old_;


public:

    // Constructor

        //- Construct from mesh and dict
        volField
        (
            const std::string& name,
            const orthoSquareMesh& mesh, 
            const Dictionary& dict
        );

        //- Construct from Field
        volField
        (
            const std::string& name,
            const orthoSquareMesh& mesh,
            const Field<Type>& field
        );

        //- Copy constructor
        volField(const volField&) = default;


    // Member Functions

        //- Return name
        const std::string name() const
        {
            return name_;
        }

        //- Return mesh reference
        const orthoSquareMesh& mesh() const
        {
            return mesh_;
        }

        //- Return boundary patches
        const std::vector<std::unique_ptr<PatchField<Type>>>& boundary() const
        {
            return boundary_;
        }

        //- Return boundary by patch index
        const PatchField<Type>& boundary(int patch) const
        {
            return *(boundary_.at(patch));
        }

        //- Update boundary value after each step
        void correctBoundaryConditions();

        //- Store old flow field
        void storePrevIter();

        //- Access old flow field
        const volField& prevIter();

        //- Relaxation
        void relax();

        //- Output flowfield
        void write(std::string path, bool includeBoundary = true) const;


    // Member operators
    
        Type& operator[](const int& a);

        const Type& operator[](const int& a) const;

        volField& operator+=(const volField&);

        volField& operator*=(const volField<double>&);

        void operator=(volField);

        volField<Type> operator-() &&;


    // Friend operators

        friend volField operator+
        (
            volField,
            const volField&
        );

        friend volField operator+
        (
            const volField&,
            volField&&
        );

        friend volField<typename pTraits<Type>::product> operator*
        (
            volField<Type>, 
            const volField<Type> &
        );

        friend volField operator*
        (
            const volField<double>&,
            volField
        );

        friend volField operator*
        (
            volField,
            const volField<double>&
        );
};


#include "field/volField.tpp"


#endif