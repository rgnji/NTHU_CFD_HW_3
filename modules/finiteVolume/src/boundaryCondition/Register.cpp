#include "utility/runTimeSelection.h"

#include "field/PatchField.h"

#include "boundaryCondition/fixedValue.h"
#include "boundaryCondition/zeroGradient.h"
#include "boundaryCondition/calculated.h"


addToTemplateTableAll(PatchField, fixedValue);
addToTemplateTableAll(PatchField, zeroGradient);
addToTemplateTableAll(PatchField, calculated);