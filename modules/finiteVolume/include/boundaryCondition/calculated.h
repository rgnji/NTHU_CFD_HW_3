#ifndef calculated_H
#define calculated_H

#include "field/PatchField.h"


template<class Type>
class calculated
:
    public PatchField<Type>
{
public:

    // Constructor

        //- Construct from dictionary
        calculated
        (
            const volField<Type>& vf,
            const Patch& patch,
            const Dictionary dict
        );

        //- Construct from new vf
        calculated
        (
            const calculated& pf,
            const volField<Type>& vf
        );


    // Member Functions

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


#include "boundaryCondition/calculated.tpp"


#endif