#ifndef volField_H
#define volField_H

#include "field/Field.h"
#include <string>
#include <memory>


class Dictionary;

class orthoSquareMesh;

template<class Type>
class PatchField;


template<class Type>
class volField
:
    public Field<Type>
{
    // Private data

        // Field name
        std::string name_;

        // Reference to mesh
        const orthoSquareMesh& mesh_;

        // Patch field list
        Field<std::unique_ptr<PatchField<Type>>> boundary_;


public:

    // Constructor

        //- Construct from mesh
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


    // Member Functions

        //- Return name
        const std::string name() const
        {
            return name_;
        }

        // Return mesh reference
        const orthoSquareMesh& mesh() const
        {
            return mesh_;
        }

        // Return boundary patches
        const std::vector<std::unique_ptr<PatchField<Type>>>& boundary() const
        {
            return boundary_;
        }

        // Return boundary by patch index
        const PatchField<Type>& boundary(int patch) const
        {
            return *(boundary_.at(patch));
        }

        // Update boundary value after each step
        void correctBoundaryConditions();

        // Output flowfield
        void write(std::string path, bool includeBoundary = true) const;


    // Member operators
    
        Type& operator[](const int& a);

        const Type& operator[](const int& a) const;
};


#include "field/volField.tpp"


#endif