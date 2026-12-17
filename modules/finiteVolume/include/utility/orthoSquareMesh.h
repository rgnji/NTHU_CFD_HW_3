#ifndef orthoSquareMesh_H
#define orthoSquareMesh_H

#include "field/Field.h"
#include "utility/Vector.h"
#include "utility/Dictionary.h"
#include "utility/Patch.h"
#include <string>


class orthoSquareMesh
{
    // Private Data

        //- Dictionary
        const Dictionary& dict_;

        // Basic Data

            // Mesh sizes (nodes)
            int Nx_, Ny_;
            double dx_, dy_;
            
            // Total cells
            int nCells_;

            // Points
            Field<Vector> points_;

            // Faces(2 points form a face in 2D meshes)
            Field<Field<int>> faces_;

            // Cell of smaller index in a pair
            Field<int> owner_;

            // Cell of larger index in a pair
            Field<int> neighbor_;

            // Patch information
            Field<Patch> patches_;


        // Derived Data

            // Cell centers
            Field<Vector> C_;

            // Cell volume
            Field<double> V_;

            // Face centers
            Field<Vector> Cf_;

            // Face normal
            Field<Vector> Sf_;

            // Face size
            Field<double> magSf_;

            // Reciprocal of cell center distance (include boundary)
            Field<double> deltaCoeffs_;

            // Interpolation weights
            // Field<double> weights_;

            // Vector between cell centers for non-orthogonal correction
            // Field<Vector> delta_;


    // Private Member Functions

        // Arrange internal mesh information
        void build();

        void buildFaces(int pointOwner, int pointNbr, Vector p, double len);

        void buildCell(int ownerPoint, int nbrPointX, int nbrPointY);

        void buildFaceCenter(int ownerPoint, int nbrPoint);

        void buildDeltaCoeffs();

        // Arrange patch information
        void buildPatch();


public:

    // Constructor

        // Construct from dictionary
        orthoSquareMesh(const Dictionary& dict);

        // Disallow bitwise copy
        orthoSquareMesh(const orthoSquareMesh&) = delete;


    // Member functions

        //- Dictionary
        const Dictionary& dict() const
        {
            return dict_;
        }

        // Number of data
        int nPoints() const
        {
            return points_.size();
        }
        int nFaces() const
        {
            return faces_.size();
        }
        int nCells() const
        {
            return nCells_;
        }
        int nInternalFaces() const
        {
            return neighbor_.size();
        }
        int nPatches() const
        {
            return patches_.size();
        }

        // Return patch information
        const Field<Patch>& patches() const
        {
            return patches_;
        }
        const Patch& patch(int pNumber) const
        {
            return patches_[pNumber];
        }
        const Patch& findPatch(std::string name) const;

        // Reference of basic data
        const Field<Vector>& points() const
        {
            return points_;
        }
        const Field<Field<int>>& faces() const
        {
            return faces_;
        }
        const Field<int>& owner() const
        {
            return owner_;
        }
        int owner(int face) const
        {
            return owner_[face];
        }
        const Field<int>& neighbor() const
        {
            return neighbor_;
        }
        int neighbor(int face) const
        {
            return neighbor_[face];
        }

        // Reference of derived data
        const Field<Vector>& C() const
        {
            return C_;
        }
        Vector C(int cell) const
        {
            return C_[cell];
        }
        const Field<double>& V() const
        {
            return V_;
        }
        double V(int cell) const
        {
            return V_[cell];
        }
        const Field<Vector>& Cf() const
        {
            return Cf_;
        }
        Vector Cf(int face) const
        {
            return Cf_[face];
        }
        const Field<Vector>& Sf() const
        {
            return Sf_;
        }
        Vector Sf(int face) const
        {
            return Sf_[face];
        }
        const Field<double>& magSf() const
        {
            return magSf_;
        }
        double magSf(int face) const
        {
            return magSf_[face];
        }
        const Field<double>& deltaCoeffs() const
        {
            return deltaCoeffs_;
        }
        double deltaCoeffs(int face) const
        {
            return deltaCoeffs_[face];
        }
        // const Field<double>& weights() const;
        // const Field<Vector>& delta() const;
};


#endif