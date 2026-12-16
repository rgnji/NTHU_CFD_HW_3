#ifndef interpolation_H
#define interpolation_H

#include "field/surfaceField.h"
#include "utility/Dictionary.h"
#include "utility/orthoSquareMesh.h"
#include "utility/runTimeSelection.h"



template<class Type>
class volField;


class Dictionary;


template<class Type>
class interpolation
{
protected:

    // Protected Member

        //- Reference of mesh
        const orthoSquareMesh& mesh_;

        //- Reference of face flux
        const surfaceField<Type>& faceFlux_;

        //- Weights of owner
        surfaceField<double> weights_;


    // Protected Member Functions

        //- Calculate weights
        virtual void calcWeights() = 0;


public:

    // Constructor

        //- Construct from dictionary
        interpolation
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux,
            const Dictionary& dict
        );


    // Destructor
    virtual ~interpolation() = default;


    // Runtime selection
    defineTable
    (
        interpolation, 
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux,
            const Dictionary& dict
        ), 
        (
            mesh,
            faceFlux,
            dict
        )
    );


    // Member Functions

        //- Calculate weights
        const surfaceField<double>& weights() const
        {
            return weights_;
        }

        //- Deferred correction flag
        virtual bool corrected() const
        {
            return false;
        }

        //- Calculate deferred correction
        virtual Field<Type> correction(const volField<Type>& psi) const {}

        //- Calculate face flux
        surfaceField<Type> interpolate
        (
            const volField<Type>& psi
        ) const;
};


#endif