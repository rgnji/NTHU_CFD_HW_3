#include "utility/Patch.h"
#include "field/surfaceField.h"
#include "utility/orthoSquareMesh.h"
#include <cmath>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

Patch::Patch
(
    const orthoSquareMesh& mesh,
    const std::string name,
    const int startFace,
    const int nFaces
)
:
    mesh_(mesh),
    name_(name),
    startFace_(startFace),
    nFaces_(nFaces),
    deltaCoeff_(nFaces_)
{}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

std::span<const double> Patch::deltaCoeffs() const
{
    const surfaceField<double>& deltaCoeffs = mesh_.deltaCoeffs();

    return std::span<const double>
    (
        deltaCoeffs.field().data() + startFace_,
        nFaces_
    );
}


std::span<const int> Patch::faceCells() const
{
    const Field<int>& owner = mesh_.owner();

    return std::span<const int>
    (
        owner.field().data() + startFace_, 
        nFaces_
    );
}