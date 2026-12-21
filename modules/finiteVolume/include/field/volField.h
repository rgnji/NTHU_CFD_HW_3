#ifndef volField_H
#define volField_H

#include "field/Field.h"
#include "utility/Tensor.h"
#include "utility/Vector.h"
#include <string>
#include <memory>


class Dictionary;

class orthoSquareMesh;

template<class Type>
class PatchField;

template<class Type>
class volField;


// Free operators
template<class Type>
volField<Type> operator+ ( volField<Type>, const volField<Type>& );

template<class Type>
volField<Type> operator+ ( const volField<Type>&, volField<Type>&& );

template<class Type>
volField<Type> operator- ( volField<Type>, const volField<Type>& );

template<class Type>
volField<Type> operator- ( const volField<Type>&, volField<Type>&& );

template<class Type>
volField<Type> operator* ( volField<Type>, double );

template<class Type>
volField<Type> operator* ( double, volField<Type> );

template<class Type>
requires (!std::is_same_v<Type, double>)
volField<Type> operator* ( volField<Type>, const volField<double>& );

template<class Type>
volField<Type> operator* ( const volField<double>&, volField<Type> );

template<class Type>
volField<Type> operator/ ( volField<Type>, double );

template<class Type>
volField<Type> operator/ ( double, volField<Type> );

template<class Type>
volField<Type> operator/ ( volField<Type>, const volField<double>& );

template<class Type>
volField<Type> operator/ ( const volField<double>&, volField<Type> );


// Class Definition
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
        std::vector<std::unique_ptr<PatchField<Type>>> boundary_;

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

        //- Construct from specific pf
        volField
        (
            const std::string& name,
            const orthoSquareMesh& mesh,
            const Field<Type>& field,
            const std::string& pfName
        );

        //- Copy constructor
        volField(const volField&);

        //- Move constructor
        volField(volField&&);


    // Destructor
    ~volField() = default;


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

        //- Return non-const boundary
        std::vector<std::unique_ptr<PatchField<Type>>>& boundaryRef()
        {
            return boundary_;
        }

        //- Return non-const boundary according to index
        PatchField<Type>& boundaryRef(int i)
        {
            return (*boundary_[i]);
        }

        //- Update boundary value after each step
        void correctBoundaryConditions();

        //- Store old flow field
        void storePrevIter();

        //- Access old flow field
        const volField& prevIter() const;

        //- Relaxation
        void relax();

        //- Output flowfield
        void write(std::string path, bool includeBoundary = true) const;

        //- Determine whether the field needs reference value
        bool needReference() const;


    // Member operators
    
        Type& operator[](const int& a);

        const Type& operator[](const int& a) const;

        //- Copy assignment operator
        volField& operator=(const volField&);

        //- Move assignment operator
        volField& operator=(volField&&);

        volField& operator+=(const volField&);

        volField& operator-=(const volField&);

        volField& operator*=(const double&);

        volField& operator*=(const volField<double>&);

        volField& operator/=(const double&);

        volField& operator/=(const volField<double>&);

        volField operator-() const &;

        volField operator-() &&;
};


#include "field/volField.tpp"


#endif