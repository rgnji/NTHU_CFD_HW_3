#include "utility/runTimeSelection.h"

#include "convectionScheme/convectionScheme.h"

#include "convectionScheme/upwind.h"
#include "convectionScheme/QUICK.h"
#include "convectionScheme/center.h"


namespace convectionSchemeType
{
    addToTemplateTableAll(convectionScheme, upwind);
    addToTemplateTableAll(convectionScheme, QUICK);
    addToTemplateTableAll(convectionScheme, center);
}
