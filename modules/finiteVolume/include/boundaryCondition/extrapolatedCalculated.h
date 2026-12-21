#ifndef extrapolatedCalculated_H
#define extrapolatedCalculated_H

#include "field/PatchField.h"


template<class Type>
class extrapolatedCalculated
:
    public PatchField<Type>
{
public:

    // Constructor

        //- Construct from dictionary
        extrapolatedCalculated
        (
            const volField<Type>& vf,
            const Patch& patch,
            const Dictionary dict
        );

        //- Construct from new vf
        extrapolatedCalculated
        (
            const extrapolatedCalculated& pf,
            const volField<Type>& vf
        );


    // Member Functions

        //- Copy object and re-bind psi_
        virtual std::unique_ptr<PatchField<Type>> clone
        (
            const volField<Type>& vf
        ) const override;

        //- Update boundary value
        virtual void evaluate() override;

        //- alpha
        virtual Field<Type> valueInternalCoeffs() const override;
        
        //- beta
        virtual Field<Type> valueBoundaryCoeffs() const override;

        //- gamma
        virtual Field<Type> gradientInternalCoeffs() const override;

        //- delta
        virtual Field<Type> gradientBoundaryCoeffs() const override;
};


#include "boundaryCondition/extrapolatedCalculated.tpp"


#endif