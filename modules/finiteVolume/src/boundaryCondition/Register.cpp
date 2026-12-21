#include "utility/Tensor.h"
#include "utility/runTimeSelection.h"

#include "field/PatchField.h"

#include "boundaryCondition/fixedValue.h"
#include "boundaryCondition/zeroGradient.h"
#include "boundaryCondition/calculated.h"
#include "boundaryCondition/extrapolatedCalculated.h"


addToTemplateTableAll(PatchField, fixedValue);
addToTemplateTableAll(PatchField, zeroGradient);
addToTemplateTableAll(PatchField, calculated);
addToTemplateTableAll(PatchField, extrapolatedCalculated);
addToTemplateTable(PatchField, extrapolatedCalculated, Tensor);