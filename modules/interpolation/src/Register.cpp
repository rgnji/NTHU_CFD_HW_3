#include "utility/runTimeSelection.h"

#include "interpolation/interpolation.h"

#include "interpolation/upwind.h"
#include "interpolation/linear.h"


namespace interpolationScheme 
{
    addToTemplateTableAll(interpolation, upwind);
    addToTemplateTableAll(interpolation, linear);
}
