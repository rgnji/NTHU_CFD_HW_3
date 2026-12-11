#ifndef linear_H
#define linear_H

#include "interpolation.h"


class Dictionary;


namespace interpolationScheme 
{


template<class Type>
class linear
:
    public interpolation<Type>
{
public:

    // Constructor

        //- Construct from dictionary
        linear(const Dictionary& dict);

        //- Default constructor
        linear() = default;


    // Destructor
    virtual ~linear() = default;


    // Member Functions

        // Calculate weights
        virtual surfaceField<double> weights
        (
            const surfaceField<double>& phi
        ) const override;
};


}


#endif