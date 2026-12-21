#pragma once

#include "field/Field.h"
#include "field/volField.h"
#include "field/surfaceField.h"
#include "field/PatchField.h"
#include "utility/orthoSquareMesh.h"
#include "utility/Dictionary.h"
#include <fstream>
#include <format>
#include <memory>
#include <type_traits>
#include <algorithm>


// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class Type>
volField<Type>::volField
(
    const std::string& name,
    const orthoSquareMesh& mesh, 
    const Dictionary& dict
)
:
    Field<Type>(mesh.nCells(), dict.get<Type>("initialValue")),
    name_(name),
    mesh_(mesh)
{
    const auto& patches = mesh.patches();
    const Dictionary& patchDict = dict.subDict("patches");
    
    for (int k=0; k<patches.size(); k++)
    {
        const std::string& name = patches[k].name();

        boundary_.push_back
        (
            PatchField<Type>::New
                (
                    patchDict.subDict(name).get<std::string>("type"),
                    *this, 
                    patches[k], 
                    patchDict.subDict(name)
                )
        );
    }
}


template<class Type>
volField<Type>::volField
(
    const std::string& name,
    const orthoSquareMesh& mesh,
    const Field<Type>& field
)
:
    Field<Type>(field),
    name_(name),
    mesh_(mesh)
{}


template<class Type>
volField<Type>::volField
(
    const std::string& name,
    const orthoSquareMesh& mesh,
    const Field<Type>& field,
    const std::string& pfName
)
:
    Field<Type>(field),
    name_(name),
    mesh_(mesh)
{
    for (int p = 0; p < mesh.nPatches(); p++)
    {
        boundary_.push_back
        (
            PatchField<Type>::New
            (
                pfName, 
                *this, 
                mesh.patch(p), 
                mesh.dict()
            )
        );
    }
}


template<class Type>
volField<Type>::volField(const volField<Type>& vf)
:
    Field<Type>(vf),
    name_(vf.name_),
    mesh_(vf.mesh_)
{
    for (const auto& pf : vf.boundary_)
        boundary_.push_back(pf->clone(*this));
}


template<class Type>
volField<Type>::volField(volField<Type>&& vf)
:
    Field<Type>(std::move(vf)),
    name_(std::move(vf.name_)),
    mesh_(vf.mesh_)
{
    for (const auto& pf : vf.boundary_)
        boundary_.push_back(pf->clone(*this));
}


// * * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * //

template<class Type>
void volField<Type>::correctBoundaryConditions()
{
    for (int p=0; p<boundary_.size(); p++)
    {
        boundary_[p]->evaluate();
    }
}


template<class Type>
void volField<Type>::storePrevIter()
{
    old_ = std::make_unique<volField<Type>>(*this);
}


template<class Type>
const volField<Type>& volField<Type>::prevIter() const
{
    return *old_;
}


template<class Type>
void volField<Type>::relax()
{
    const Dictionary& dict = mesh_.dict();
    double alpha = dict.subDict("relax").get<double>(name_);

    *this = alpha * (*this) + (1 - alpha) * (*old_);
    this->correctBoundaryConditions();
}


template<class Type>
void volField<Type>::write(std::string path, bool includeBoundary) const
{
    static_assert
    (
        std::is_same_v<Type, double>, 
        "write(path, includeBoundary) is only for scalar field."
    );

    std::ofstream file(path);
    file << "x,y," << name_ << "\n";

    const auto& C = mesh_.C();
    for (int k = 0; k < C.size(); k++)
    {
        file << std::format("{:.8e},{:.8e},{:.8e}\n", C[k].x, C[k].y, this->get(k));
    }

    if (includeBoundary)
    {
        const auto& Cf = mesh_.Cf();
        for (int p = 0; p < boundary_.size(); p++)
        {
            const Patch& patch = boundary_[p]->patch();
            for (int k = 0; k < patch.nFaces(); k++)
            {
                const int& f = patch.startFace() + k;
                file << std::format
                (
                    "{:.8e},{:.8e},{:.8e}\n", 
                    Cf[f].x, Cf[f].y, boundary_[p]->get(k)
                );
            }
        }
    }
}


template<class Type>
bool volField<Type>::needReference() const
{
    for (const auto& pf : boundary_)
        if (!pf->assignable())
            return false;
    return true;
}


// * * * * * * * * * * * * * *  Member operators * * * * * * * * * * * * * * //

template<class Type>
Type& volField<Type>::operator[](const int& a)
{
    return Field<Type>::operator[](a);
}


template<class Type>
const Type& volField<Type>::operator[](const int& a) const
{
    return Field<Type>::operator[](a);
}


template<class Type>
volField<Type>& volField<Type>::operator=(const volField<Type>& vf)
{
    if (this == &vf) return *this;
    Field<Type>::operator=(vf);
    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator=(volField<Type>&& vf)
{
    Field<Type>::operator=(std::move(vf));
    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator+=(const volField<Type>& vf)
{
    Field<Type>::operator+=(vf);

    if (vf.boundary().size() == boundary_.size())
        for (int p = 0; p < boundary_.size(); p++)
            if (boundary_[p]->assignable())
                static_cast<Field<Type>&>(*boundary_[p]) += vf.boundary(p);

    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator-=(const volField<Type>& vf)
{
    Field<Type>::operator-=(vf);

    if (vf.boundary().size() == boundary_.size())
        for (int p = 0; p < boundary_.size(); p++)
            if (boundary_[p]->assignable())
                static_cast<Field<Type>&>(*boundary_[p]) -= vf.boundary(p);

    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator*=(const double& s)
{
    Field<Type>::operator*=(s);
    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator*=(const volField<double>& vf)
{
    Field<Type>::operator*=(vf);

    if (vf.boundary().size() == boundary_.size())
        for (int p = 0; p < boundary_.size(); p++)
            if (boundary_[p]->assignable())
                static_cast<Field<Type>&>(*boundary_[p]) *= vf.boundary(p);

    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator/=(const double& s)
{
    Field<Type>::operator/=(s);
    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator/=(const volField<double>& vf)
{
    Field<Type>::operator/=(vf);

    if (vf.boundary().size() == boundary_.size())
        for (int p = 0; p < boundary_.size(); p++)
            if (boundary_[p]->assignable())
                static_cast<Field<Type>&>(*boundary_[p]) /= vf.boundary(p);

    return *this;
}


template<class Type>
volField<Type> volField<Type>::operator-() const &
{
    volField<Type> res(*this);
    res.negate();
    return res;
}


template<class Type>
volField<Type> volField<Type>::operator-() &&
{
    this->negate();
    return std::move(*this);
}


// * * * * * * * * * * * * * * *  Free operators * * * * * * * * * * * * * * //

template<class Type>
volField<Type> operator+ ( volField<Type> A, const volField<Type>& B )
{
    A += B;
    return A;
}


template<class Type>
volField<Type> operator+ ( const volField<Type>& A, volField<Type>&& B )
{
    B += A;
    return std::move(B);
}


template<class Type>
volField<Type> operator- ( volField<Type> A, const volField<Type>& B )
{
    A -= B;
    return A;
}


template<class Type>
volField<Type> operator- ( const volField<Type>& A, volField<Type>&& B )
{
    B.negate();
    B += A;
    return std::move(B);
}


template<class Type>
volField<Type> operator* ( volField<Type> A, double s )
{
    A *= s;
    return A;
}


template<class Type>
volField<Type> operator* ( double s, volField<Type> A )
{
    A *= s;
    return A;
}


template<class Type>
requires (!std::is_same_v<Type, double>)
volField<Type> operator* ( volField<Type> A, const volField<double>& s )
{
    A *= s;
    return A;
}


template<class Type>
volField<Type> operator* ( const volField<double>& s, volField<Type> A )
{
    A *= s;
    return A;
}


template<class Type>
volField<Type> operator/ ( volField<Type> A, double s )
{
    A /= s;
    return A;
}


template<class Type>
volField<Type> operator/ ( double s, volField<Type> A )
{
    std::transform
    (
        A.field().begin(),
        A.field().end(),
        A.fieldList().begin(),
        [s](Type a)
        {
            return s / a;
        }
    );
    return A;
}


template<class Type>
volField<Type> operator/ ( volField<Type> A, const volField<double>& s)
{
    A /= s;
    return A;
}


template<class Type>
volField<Type> operator/ ( const volField<double>& s, volField<Type> A )
{
    std::transform
    (
        A.field().begin(),
        A.field().end(),
        s.field().begin(),
        A.fieldList().begin(),
        [](Type a, double b)
        {
            return b / a;
        }
    );
    return A;
}