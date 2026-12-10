#include "utility/runTimeSelection.h"

#include "field/PatchField.h"

#include "boundaryCondition/fixedValue.h"
#include "boundaryCondition/zeroGradient.h"


addToTemplateTableAll(PatchField, fixedValue);
addToTemplateTableAll(PatchField, zeroGradient);
