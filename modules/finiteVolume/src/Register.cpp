#include "utility/instantiation.h"

#include "finiteVolume/interpolation.h"
#include "finiteVolume/upwind.h"
#include "finiteVolume/linear.h"

#include "finiteVolume/GaussGradScheme.h"


namespace interpolationScheme 
{
    addToTemplateTableAll(interpolation, upwind);
    addToTemplateTableAll(interpolation, linear);
}


instantiate(GaussGradScheme);