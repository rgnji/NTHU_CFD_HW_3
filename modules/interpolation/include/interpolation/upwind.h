#ifndef upwind_H
#define upwind_H

#include "interpolation.h"
#include "utility/Dictionary.h"


namespace interpolationScheme 
{


template<class Type>
class upwind
:
    public interpolation<Type>
{
public:

    // Constructor

        //- Construct from dictionary
        upwind(const Dictionary& dict)
        {};


    // Destructor
    virtual ~upwind() = default;


    // Member Functions

        // Calculate weights
        virtual surfaceField<double> weights
        (
            const surfaceField<double>& phi
        ) const override;
};


}


#endif