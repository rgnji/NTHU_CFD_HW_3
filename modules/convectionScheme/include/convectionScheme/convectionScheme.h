#ifndef convectionScheme_H
#define convectionScheme_H

#include "field/surfaceField.h"
#include "utility/runTimeSelection.h"


class Dictionary;

template<class Type>
class fvMatrix;


template<class Type>
class convectionScheme
{
public:

    // Destructor
    virtual ~convectionScheme() = default;

    // Runtime Selection

        defineTable
        (
            convectionScheme,
            (),
            ()
        );


    // Member Functions

        // Interpolation weights for implicit part
        virtual surfaceField<double> weights
        (
            const surfaceField<double>&
        ) const = 0;

        // Deferred correction
        virtual void correct
        (
            fvMatrix<Type>& eqn,
            const surfaceField<double>& phi
        ) const 
        {}

        // Generate fvMatrix
        void add
        (
            fvMatrix<Type>& eqn,
            const surfaceField<double>& phi,
            const surfaceField<double>& weights
        );

        // Call weights
        void add
        (
            fvMatrix<Type>& eqn,
            const surfaceField<double>& phi
        );
};


#include "convectionScheme/convectionScheme.tpp"


#endif