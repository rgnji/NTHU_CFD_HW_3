#ifndef QUICK_H
#define QUICK_H

#include "finiteVolume/interpolation.h"


namespace interpolationScheme
{


template<class Type>
class QUICK
:
    public interpolation<Type>
{
protected:

    // Protected Member Functions

        //- Calculate weights
        virtual void calcWeights() override;


public:

    // Constructor

        //- Construct from dictionary
        QUICK
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux,
            const Dictionary& dict
        );


    // Destructor
    virtual ~QUICK() = default;


    // Member Functions

        //- Deferred correction flag
        virtual bool corrected() const override
        {
            return true;
        }

        //- Calculate deferred correction
        virtual Field<Type> correction
        (
            const volField<Type>& psi
        ) const override;
};


}


#include "finiteVolume/QUICK.tpp"


#endif 