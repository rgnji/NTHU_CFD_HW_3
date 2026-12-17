#ifndef orthoSquareMesh_H
#define orthoSquareMesh_H

#include "utility/Vector.h"
#include "utility/Dictionary.h"
#include "utility/Patch.h"
#include <vector>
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
            std::vector<Vector> points_;

            // Faces(2 points form a face in 2D meshes)
            std::vector<std::vector<int>> faces_;

            // Cell of smaller index in a pair
            std::vector<int> owner_;

            // Cell of larger index in a pair
            std::vector<int> neighbor_;

            // Patch information
            std::vector<Patch> patches_;


        // Derived Data

            // Cell centers
            std::vector<Vector> C_;

            // Cell volume
            std::vector<double> V_;

            // Face centers
            std::vector<Vector> Cf_;

            // Face normal
            std::vector<Vector> Sf_;

            // Face size
            std::vector<double> magSf_;

            // Reciprocal of cell center distance (include boundary)
            std::vector<double> deltaCoeffs_;

            // Interpolation weights
            // std::vector<double> weights_;

            // Vector between cell centers for non-orthogonal correction
            // std::vector<Vector> delta_;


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
        const std::vector<Patch>& patches() const
        {
            return patches_;
        }
        const Patch& patch(int pNumber) const
        {
            return patches_.at(pNumber);
        }
        const Patch& findPatch(std::string name) const;

        // Reference of basic data
        const std::vector<Vector>& points() const
        {
            return points_;
        }
        const std::vector<std::vector<int>>& faces() const
        {
            return faces_;
        }
        const std::vector<int>& owner() const
        {
            return owner_;
        }
        int owner(int face) const
        {
            return owner_.at(face);
        }
        const std::vector<int>& neighbor() const
        {
            return neighbor_;
        }
        int neighbor(int face) const
        {
            return neighbor_.at(face);
        }

        // Reference of derived data
        const std::vector<Vector>& C() const
        {
            return C_;
        }
        Vector C(int cell) const
        {
            return C_.at(cell);
        }
        const std::vector<double>& V() const
        {
            return V_;
        }
        double V(int cell) const
        {
            return V_.at(cell);
        }
        const std::vector<Vector>& Cf() const
        {
            return Cf_;
        }
        Vector Cf(int face) const
        {
            return Cf_.at(face);
        }
        const std::vector<Vector>& Sf() const
        {
            return Sf_;
        }
        Vector Sf(int face) const
        {
            return Sf_.at(face);
        }
        const std::vector<double>& magSf() const
        {
            return magSf_;
        }
        double magSf(int face) const
        {
            return magSf_.at(face);
        }
        const std::vector<double>& deltaCoeffs() const
        {
            return deltaCoeffs_;
        }
        double deltaCoeffs(int face) const
        {
            return deltaCoeffs_.at(face);
        }
        // const std::vector<double>& weights() const;
        // const std::vector<Vector>& delta() const;
};


#endif