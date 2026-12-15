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
        virtual void calcWeights() override;


public:

    // Constructor

        //- Construct from dictionary
        linear
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux,
            const Dictionary& dict
        );

        //- Construct without dictionary
        linear
        (
            const orthoSquareMesh& mesh,
            const surfaceField<Type>& faceFlux
        );


    // Destructor
    virtual ~linear() = default;
};


}


#include "finiteVolume/linear.tpp"


#endif