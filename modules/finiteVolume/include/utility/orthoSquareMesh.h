#ifndef orthoSquareMesh_H
#define orthoSquareMesh_H

#include "field/Field.h"
#include "utility/Vector.h"
#include "utility/Dictionary.h"
#include "utility/Patch.h"
#include <array>
#include <memory>
#include <string>


template<class Type>
class surfaceField;

template<class Type>
class volField;


class orthoSquareMesh
{
    // Private Data

        //- Dictionary
        const Dictionary& dict_;

        //- Times step size
        const double deltaT_;

        // Basic Data

            // Mesh sizes (nodes)
            int Nx_, Ny_;
            double dx_, dy_;
            
            // Total cells
            int nCells_;

            //- Total faces
            int nFaces_;

            // Points
            Field<Vector> points_;

            // Faces(2 points form a face in 2D meshes)
            Field<std::array<int, 2>> faces_;

            // Cell of smaller index in a pair
            Field<int> owner_;

            // Cell of larger index in a pair
            Field<int> neighbor_;

            // Patch information
            Field<Patch> patches_;


        // Derived Data

            // Cell centers
            std::unique_ptr<volField<Vector>> C_;

            // Cell volume
            std::unique_ptr<volField<double>> V_;

            // Face centers
            std::unique_ptr<surfaceField<Vector>> Cf_;

            // Face normal
            std::unique_ptr<surfaceField<Vector>> Sf_;

            // Face size
            std::unique_ptr<surfaceField<double>> magSf_;

            // Reciprocal of cell center distance (include boundary)
            std::unique_ptr<surfaceField<double>> deltaCoeffs_;

            // Interpolation weights
            // std::unique_ptr<surfaceField<double>> weights_;

            // Vector between cell centers for non-orthogonal correction
            // std::unique_ptr<surfaceField<Vector>> delta_;


    // Private Member Functions

        //- Arrange internal mesh information
        void build();

        //- Arrange patch information
        void buildPatch
        (
            Field<Vector>& C,
            Field<double>& V,
            Field<Vector>& Cf,
            Field<Vector>& Sf,
            Field<double>& magSf,
            Field<double>& deltaCoeffs
        );

        //- face
        void buildFaces(int pointOwner, int pointNbr);
        
        //- Cf
        void buildFaceCenter
        (
            Field<Vector>& field, 
            int ownerPoint, 
            int nbrPoint
        );

        //- Sf
        void buildSf(Field<Vector>& field, Vector p, double len);

        //- magSf
        void buildMagSf(Field<double>& field, double len);

        //- C
        void buildCell
        (
            Field<Vector>& field, 
            int ownerPoint,
            int nbrPointX,
            int nbrPointY
        );

        //- V
        void buildVolume
        (
            Field<double>& field, 
            int ownerPoint,
            int nbrPointX,
            int nbrPointY
        );

        //- deltaCoeffs
        void buildDeltaCoeffs
        (
            Field<Vector>& C, 
            Field<Vector>& Cf,
            Field<double>& deltaCoeffs
        );

        //- Put temperary Field into surfaceField and volField
        void buildDerived
        (
            Field<Vector>& C,
            Field<double>& V,
            Field<Vector>& Cf,
            Field<Vector>& Sf,
            Field<double>& magSf,
            Field<double>& deltaCoeffs
        );

        
public:

    // Constructor

        // Construct from dictionary
        orthoSquareMesh(const Dictionary& dict);

        // Disallow bitwise copy
        orthoSquareMesh(const orthoSquareMesh&) = delete;


    // Destructor
    ~orthoSquareMesh();


    // Member functions

        //- Dictionary
        const Dictionary& dict() const
        {
            return dict_;
        }

        //- deltaT
        const double& deltaT() const
        {
            return deltaT_;
        }

        //- Number of data
        int nPoints() const
        {
            return points_.size();
        }
        int nFaces() const
        {
            return nFaces_;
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

        //- Return patch information
        const Field<Patch>& patches() const
        {
            return patches_;
        }
        const Patch& patch(int pNumber) const
        {
            return patches_[pNumber];
        }
        const Patch& findPatch(std::string name) const;

        //- Reference of basic data object
        const Field<Vector>& points() const
        {
            return points_;
        }
        const Field<std::array<int, 2>>& faces() const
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

        //- Reference of derived data object
        const volField<Vector>& C() const
        {
            return *C_;
        }
        const volField<double>& V() const
        {
            return *V_;
        }
        const surfaceField<Vector>& Cf() const
        {
            return *Cf_;
        }
        const surfaceField<Vector>& Sf() const
        {
            return *Sf_;
        }
        const surfaceField<double>& magSf() const
        {
            return *magSf_;
        }
        const surfaceField<double>& deltaCoeffs() const
        {
            return *deltaCoeffs_;
        }

        //- Pass derived data by index
        Vector C(int cell) const;
        double V(int cell) const;
        Vector Cf(int face) const;
        Vector Sf(int face) const;
        double magSf(int face) const;
        double deltaCoeffs(int face) const;
};


#endif