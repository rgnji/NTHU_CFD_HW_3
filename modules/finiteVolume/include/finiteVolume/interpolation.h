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


    // Protected Member Functions

        //- Calculate weights
        virtual surfaceField<double> calcWeights() const = 0;


public:

    // Constructor

        //- Construct from mesh for flux calculation
        interpolation
        (
            const orthoSquareMesh& mesh
        );


    // Destructor
    virtual ~interpolation() = default;


    // Runtime selection
    defineTable
    (
        interpolation, 
        (
            const orthoSquareMesh& mesh,
            const surfaceField<double>& faceFlux,
            const Dictionary& dict
        ), 
        (
            mesh,
            faceFlux,
            dict
        )
    );


    // Member Functions

        //- Return mesh
        const orthoSquareMesh& mesh() const
        {
            return mesh_;
        }

        //- Calculate weights
        surfaceField<double> weights() const
        {
            return calcWeights();
        }

        //- Deferred correction flag
        virtual bool corrected() const
        {
            return false;
        }

        //- Calculate deferred correction
        virtual Field<Type> correction(const volField<Type>& psi) const 
        {
            return Field<Type>();
        }

        //- Calculate face flux
        surfaceField<Type> interpolate
        (
            const volField<Type>& psi
        ) const;
};


#include "finiteVolume/interpolation.tpp"


#endif