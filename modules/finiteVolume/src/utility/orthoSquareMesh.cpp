#include "utility/orthoSquareMesh.h"
#include "field/Field.h"
#include "field/volField.h"
#include "field/surfaceField.h"
#include "utility/Dictionary.h"
#include "utility/Vector.h"
#include <iostream>
#include <cmath>
#include <memory>

// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

orthoSquareMesh::orthoSquareMesh(const Dictionary& dict)
:
    dict_(dict),
    deltaT_(dict.get<double>("deltaT")),
    Nx_(dict.get<std::vector<int>>("node").at(0)),
    Ny_(dict.get<std::vector<int>>("node").at(1)),
    dx_(dict.get<Vector>("size").x),
    dy_(dict.get<Vector>("size").y),
    nCells_((Nx_ - 1) * (Ny_ - 1)),
    nFaces_((Nx_ - 1) * Ny_ + (Ny_ - 1) * Nx_),
    points_(Nx_ * Ny_)
{
    build();
}


// * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * * //

orthoSquareMesh::~orthoSquareMesh() = default;


// * * * * * * * * * * * * * Private Member Functions * * * * * * * * * * * *//

void orthoSquareMesh::build()
{
    Field<Vector> C(nCells_);
    Field<double> V(nCells_);
    Field<Vector> Cf(nFaces_);
    Field<Vector> Sf(nFaces_);
    Field<double> magSf(nFaces_);
    Field<double> deltaCoeffs(nFaces_);

    // Build points
    for (int j=0; j<Nx_; j++)
    {
        for (int i=0; i<Ny_; i++)
        {
            int index = j * Nx_ + i;
            points_[index] = {i*dx_, j*dy_};
        }
    }

    // Build owner, neighbor and faces
    int cellNumX = Nx_ - 1;
    int cellNumY = Ny_ - 1;

    for (int j=0; j<cellNumY; j++)
    {
        for (int i=0; i<cellNumX; i++)
        {
            int owner = j * cellNumX + i;

            // E
            if (i + 1 < cellNumX)
            {
                owner_.push_back(owner);
                neighbor_.push_back(owner + 1);

                buildFaces
                (
                    j * Nx_ + (i + 1),
                    (j + 1) * Nx_ + (i + 1)
                );
                buildFaceCenter
                (
                    Cf,
                    j * Nx_ + i + 1,
                    (j + 1) * Nx_ + i + 1
                );
                buildSf(Sf, {1.0, 0.0}, dy_);
                buildMagSf(magSf, dy_);
            }

            // N
            if (j + 1 < cellNumY)
            {
                owner_.push_back(owner);
                neighbor_.push_back(owner + cellNumX);

                buildFaces
                (
                    (j + 1) * Nx_ + i,
                    (j + 1) * Nx_ + (i + 1)
                );
                buildFaceCenter
                (
                    Cf,
                    (j + 1) * Nx_ + i,
                    (j + 1) * Nx_ + i + 1
                );
                buildSf(Sf, {0.0, 1.0}, dx_);
                buildMagSf(magSf, dx_);
            }

            // owner index = point index at bottom left of the cell
            buildCell
            (
                C,
                j * Nx_ + i,
                j * Nx_ + i + 1,
                (j + 1) * Nx_ + i
            );
            buildVolume
            (
                V,
                j * Nx_ + i,
                j * Nx_ + i + 1,
                (j + 1) * Nx_ + i
            );
        }
    }

    buildPatch(C, V, Cf, Sf, magSf, deltaCoeffs);
    buildDeltaCoeffs(C, deltaCoeffs);
    buildDerived(C, V, Cf, Sf, magSf, deltaCoeffs);
}


void orthoSquareMesh::buildPatch
(
    Field<Vector>& C,
    Field<double>& V,
    Field<Vector>& Cf,
    Field<Vector>& Sf,
    Field<double>& magSf,
    Field<double>& deltaCoeffs
)
{
    int cellNumX = Nx_ - 1;
    int cellNumY = Ny_ - 1;

    // left patch
    int leftStart = faces_.size();
    for (int j=0; j<cellNumY; j++)
    {
        owner_.push_back(j * cellNumX);

        buildFaces
        (
            j * Nx_,
            (j + 1) * Nx_
        );
        buildFaceCenter
        (
            Cf, 
            j * Nx_, 
            (j + 1) * Nx_
        );
        buildSf(Sf, {-1.0, 0.0}, dy_);
        buildMagSf(magSf, dy_);
    }

    // right patch
    int rightStart = faces_.size();
    for (int j=0; j<cellNumY; j++)
    {
        owner_.push_back((j + 1) * cellNumX - 1);

        buildFaces
        (
            (j + 1) * Nx_ - 1,
            (j + 2) * Nx_ - 1
        );
        buildFaceCenter
        (
            Cf,
            (j + 1) * Nx_ - 1, 
            (j + 2) * Nx_ - 1
        );
        buildSf(Sf, {1.0, 0.0}, dy_);
        buildMagSf(magSf, dy_);
    }

    // bottom patch
    int bottomStart = faces_.size();
    for (int i=0; i<cellNumX; i++)
    {
        owner_.push_back(i);

        buildFaces
        (
            i,
            i + 1
        );
        buildFaceCenter
        (
            Cf,
            i, 
            i+1
        );
        buildSf(Sf, {0.0, -1.0}, dx_);
        buildMagSf(magSf, dx_);
    }
    
    // top patch
    int topStart = faces_.size();
    for (int i=0; i<cellNumX; i++)
    {
        owner_.push_back((cellNumY - 1) * cellNumX + i);

        buildFaces
        (
            (Ny_ - 1) * Nx_ + i,
            (Ny_ - 1) * Nx_ + i + 1
        );
        buildFaceCenter
        (
            Cf,
            (Ny_ - 1) * Nx_ + i,
            (Ny_ - 1) * Nx_ + i + 1
        );
        buildSf(Sf, {0.0, 1.0}, dx_);
        buildMagSf(magSf, dx_);
    }

    patches_.push_back
    (
        Patch(*this, "left", leftStart, cellNumY)
    );
    patches_.push_back
    (
        Patch(*this, "right", rightStart, cellNumY)
    );
    patches_.push_back
    (
        Patch(*this, "bottom", bottomStart, cellNumX)
    );
    patches_.push_back
    (
        Patch(*this, "top", topStart, cellNumX)
    );
}


void orthoSquareMesh::buildDerived
(
    Field<Vector> &C, 
    Field<double> &V, 
    Field<Vector> &Cf, 
    Field<Vector> &Sf, 
    Field<double> &magSf, 
    Field<double> &deltaCoeffs
)
{
    C_ = std::make_unique<volField<Vector>>("C", *this, C);
    V_ = std::make_unique<volField<double>>("V", *this, V);
    Cf_ = std::make_unique<surfaceField<Vector>>(*this, Cf);
    Sf_ = std::make_unique<surfaceField<Vector>>(*this, Sf);
    magSf_ = std::make_unique<surfaceField<double>>(*this, magSf);
    deltaCoeffs_ = 
        std::make_unique<surfaceField<double>>(*this, deltaCoeffs);
}


void orthoSquareMesh::buildFaces(int ownerPoint, int nbrPoint)
{
    faces_.push_back
    (
        {ownerPoint, nbrPoint}
    );
}


void orthoSquareMesh::buildFaceCenter
(
    Field<Vector>& field, 
    int ownerPoint, 
    int nbrPoint
)
{
    field.push_back
    (
        {
            0.5*(points_[ownerPoint].x + points_[nbrPoint].x),
            0.5*(points_[ownerPoint].y + points_[nbrPoint].y)
        }
    );
}


void orthoSquareMesh::buildSf(Field<Vector> &field, Vector p, double len)
{
    field.push_back(p * len);
}


void orthoSquareMesh::buildMagSf(Field<double> &field, double len)
{
    field.push_back(len);
}


void orthoSquareMesh::buildCell
(
    Field<Vector> &field, 
    int ownerPoint, 
    int nbrPointX, 
    int nbrPointY
)
{
    field.push_back
    (
        {
            0.5*(points_[ownerPoint].x + points_[nbrPointX].x),
            0.5*(points_[ownerPoint].y + points_[nbrPointY].y)
        }
    );

    
}


void orthoSquareMesh::buildVolume
(
    Field<double> &field, 
    int ownerPoint, 
    int nbrPointX, 
    int nbrPointY
)
{
    field.push_back
    (
        std::abs(points_[ownerPoint].x - points_[nbrPointX].x)
      * std::abs(points_[ownerPoint].y - points_[nbrPointY].y)
    );
}


void orthoSquareMesh::buildDeltaCoeffs(Field<Vector>& C, Field<double>& field)
{
    for (int k=0; k<neighbor_.size(); k++)
    {
        int owner = owner_[k];
        int nbr = neighbor_[k];
        Vector ownerC = C[owner];
        Vector nbrC = C[nbr];

        field.push_back
        (
            1.0
          / pow
            (
                (ownerC.x - nbrC.x) * (ownerC.x - nbrC.x)
              + (ownerC.y - nbrC.y) * (ownerC.y - nbrC.y),
                0.5
            )
        );
    }

    for (int k=0; k<patches_.size(); k++)
    {
        field.fieldList().insert
        (
            field.fieldList().end(),
            patches_[k].deltaCoeffs().begin(),
            patches_[k].deltaCoeffs().end()
        );
    }
}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

const Patch& orthoSquareMesh::findPatch(std::string name) const
{
    for (int k=0; k<patches_.size(); k++)
        if (name == patches_[k].name())
            return patches_[k];

    std::cout << 
    "Not a patch name. (At orthoSquareMesh::patchInfo(std::string)): "
    << name << std::endl;

    std::abort();
}


Vector orthoSquareMesh::C(int cell) const
{
    return (*C_)[cell];
}


double orthoSquareMesh::V(int cell) const
{
    return (*V_)[cell];
}


Vector orthoSquareMesh::Cf(int face) const
{
    return (*Cf_)[face];
}


Vector orthoSquareMesh::Sf(int face) const
{
    return (*Sf_)[face];
}


double orthoSquareMesh::magSf(int face) const
{
    return (*magSf_)[face];
}


double orthoSquareMesh::deltaCoeffs(int face) const
{
    return (*deltaCoeffs_)[face];
}