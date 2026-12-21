#ifndef linear_H
#define linear_H

#include "finiteVolume/interpolation.h"


namespace interpolationScheme 
{


template<class Type>
class linear
:
    public interpolation<Type>
{
protected:

    // Protected Member Functions

        //- Calculate weights
        virtual surfaceField<double> calcWeights() const override;


public:

    // Constructor

        //- Construct from dictionary
        linear
        (
            const orthoSquareMesh& mesh,
            const surfaceField<double>& phi,
            const Dictionary& dict
        );

        //- Construct without dictionary for flux calculation
        linear
        (
            const orthoSquareMesh& mesh
        );


    // Destructor
    virtual ~linear() = default;
};


}


#include "finiteVolume/linear.tpp"


#endif