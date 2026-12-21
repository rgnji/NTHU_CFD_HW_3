#ifndef upwind_H
#define upwind_H

#include "field/surfaceField.h"
#include "finiteVolume/interpolation.h"


namespace interpolationScheme 
{


template<class Type>
class upwind
:
    public interpolation<Type>
{
    // Private Member

        //- Face flux
        const surfaceField<double>& phi_;


protected:

    // Protected Member Functions

        //- Calculate weights
        virtual surfaceField<double> calcWeights() const override;


public:

    // Constructor

        //- Construct from dictionary
        upwind
        (
            const orthoSquareMesh& mesh,
            const surfaceField<double>& phi,
            const Dictionary& dict
        );


    // Destructor
    virtual ~upwind() = default;
};


}


#include "finiteVolume/upwind.tpp"


#endif