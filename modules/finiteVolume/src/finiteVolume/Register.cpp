#include "finiteVolume/interpolation.h"
#include "finiteVolume/upwind.h"
#include "finiteVolume/linear.h"
#include "finiteVolume/QUICK.h"
#include "utility/runTimeSelection.h"


namespace interpolationScheme 
{
    addToTemplateTableAll(interpolation, upwind);
    addToTemplateTableAll(interpolation, linear);
    addToTemplateTableAll(interpolation, QUICK);
}