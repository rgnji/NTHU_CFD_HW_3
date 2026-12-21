#ifndef PatchField_H
#define PatchField_H

#include "utility/runTimeSelection.h"
#include "field/Field.h"
#include "utility/Dictionary.h"
#include <memory>


class Patch;

template<class Type>
class volField;


template<class Type>
class PatchField
:
    public Field<Type>
{
    // Private data

        //- Reference to volField
        const volField<Type>& psi_;

        //- Geometric information of patch
        const Patch& patch_;


public:

    // Constructor

        //- Construct from dictionary
        PatchField
        (
            const volField<Type>& vf,
            const Patch& patch,
            const Dictionary dict
        );

        //- Construct from new vf
        PatchField
        (
            const PatchField& pf,
            const volField<Type>& vf
        );


    // Destructor
    virtual ~PatchField() = default;


    // Runtime Selection

        defineTable
        (
            PatchField,
            (
                const volField<Type>& vf,
                const Patch& patch,
                const Dictionary dict
            ),
            (
                vf,
                patch,
                dict
            )
        );


    // Member Functions

        //- Overwrite flag
        virtual bool assignable() const 
        { 
            return true; 
        }

        //- Copy object and re-bind psi_
        virtual std::unique_ptr<PatchField> clone
        (
            const volField<Type>& vf
        ) const = 0;

        //- Return volField
        const volField<Type>& psi() const
        {
            return psi_;
        }

        //- Return patch
        const Patch& patch() const
        {
            return patch_;
        }

        //- Return cell value next to the boundary face
        Field<Type> patchInternalField() const;
        
        //- Update boundary value
        virtual void evaluate() {};

        //- Return boundary face normal gradient
        virtual Field<Type> snGrad() const;

        //- alpha
        virtual Field<Type> valueInternalCoeffs() const = 0;
        
        //- beta
        virtual Field<Type> valueBoundaryCoeffs() const = 0;

        //- gamma
        virtual Field<Type> gradientInternalCoeffs() const = 0;

        //- delta
        virtual Field<Type> gradientBoundaryCoeffs() const = 0;


    // Member operators

        PatchField& operator=(const PatchField& pf);

        PatchField& operator=(const Field<Type>& f);
};


#include "field/PatchField.tpp"


#endif