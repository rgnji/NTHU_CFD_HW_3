#ifndef fixedValue_H
#define fixedValue_H

#include "field/PatchField.h"


class Dictionary;

class Patch;

template<class Type>
class volField;


template<class Type>
class fixedValue
:
    public PatchField<Type>
{
public:

    // Constructor

        //- Construct from dictionary
        fixedValue
        (
            const volField<Type>& psi,
            const Patch& patch,
            const Dictionary dict
        );

        //- Construct from new vf
        fixedValue
        (
            const fixedValue& pf,
            const volField<Type>& vf
        );


    // Member Functions

        //- Overwrite flag
        virtual bool assignable() const 
        { 
            return false; 
        }

        //- Copy object and re-bind psi_
        virtual std::unique_ptr<PatchField<Type>> clone
        (
            const volField<Type>& vf
        ) const override;

        //- alpha
        virtual Field<Type> valueInternalCoeffs() const override;

        //- beta
        virtual Field<Type> valueBoundaryCoeffs() const override;

        //- gamma
        virtual Field<Type> gradientInternalCoeffs() const override;

        //- delta
        virtual Field<Type> gradientBoundaryCoeffs() const override;
};


#include "boundaryCondition/fixedValue.tpp"


#endif