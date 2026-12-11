#ifndef interpolation_H
#define interpolation_H

#include "utility/Dictionary.h"
#include "utility/runTimeSelection.h"


template<class Type>
class surfaceField;


template<class Type>
class volField;


template<class Type>
class interpolation
{
public:

    // Constructor

        //- Construct from dictionary
        interpolation(const Dictionary& dict)
        {}


    // Destructor
    virtual ~interpolation() = default;


    // Runtime selection
    defineTable
    (
        interpolation, 
        (const Dictionary& dict), 
        (dict)
    );


    // Member Functions

        //- Calculate weights
        virtual surfaceField<double> weights
        (
            const surfaceField<double>& phi
        ) const = 0;
};


#endif