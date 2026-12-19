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
    Field<Type>(mesh.nCells(), dict.get<double>("initialValue")),
    name_(name),
    mesh_(mesh)
{
    const auto& patches = mesh.patches();
    const Dictionary& patchDict = dict.subDict("patches");
    
    for (int k=0; k<patches.size(); k++)
    {
        std::string name = patches[k].name();

        boundary_.push_back
        (
            PatchField<Type>::New
                (*this, patches[k], patchDict.subDict(name))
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
const volField<Type>& volField<Type>::prevIter()
{
    return *old_;
}


template<class Type>
void volField<Type>::relax()
{
    const Dictionary& dict = mesh_.dict();
    double alpha = dict.subDict("relax").get<double>(name_);

    this->fieldList() = alpha * this->field() + (1 - alpha) * old_->field();
}


template<class Type>
void volField<Type>::write(std::string path, bool includeBoundary) const
{
    static_assert(std::is_same_v<Type, double>, 
        "write(path, includeBoundary) is only for scalar field.");

    std::ofstream file(path);
    file << "x,y," << name_ << "\n";

    const auto& C = mesh_.C();
    for (int k=0; k<C.size(); k++)
    {
        file << std::format("{:.8e},{:.8e},{:.8e}\n", C[k].x, C[k].y, this->get(k));
    }

    if (includeBoundary)
    {
        const auto& Cf = mesh_.Cf();
        for (int p=0; p<boundary_.size(); p++)
        {
            const Patch& patch = boundary_[p]->patch();
            for (int k=0; k<patch.nFaces(); k++)
            {
                const int& f = patch.startFace() + k;
                file << std::format
                (
                    "{:.8e},{:.8e},{:.8e}\n", 
                    Cf[f].x, Cf[f].y, boundary_[p]->get(f)
                );
            }
        }
    }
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
volField<Type>& volField<Type>::operator+=(const volField<Type>& field)
{
    Field<Type>::operator+=(field);
    return *this;
}


template<class Type>
volField<Type>& volField<Type>::operator*=(const volField<double>& s)
{
    Field<Type>::operator*=(s);
    return *this;
}


template<class Type>
void volField<Type>::operator=(volField<Type> field)
{
    this->fieldList() = field.field();
}


template<class Type>
volField<Type> volField<Type>::operator-() &&
{
    return Field<Type>::operator-(*this);
}


// * * * * * * * * * * * * * *  Friend operators * * * * * * * * * * * * * * //

template<class Type>
volField<Type> operator+
(
    volField<Type> A,
    const volField<Type>& B
)
{
    A += B;
    return std::move(A);
}


template<class Type>
volField<Type> operator+
(
    const volField<Type>& A,
    volField<Type>&& B
)
{
    B += A;
    return std::move(B);
}


template<class Type>
volField<typename pTraits<Type>::product> operator*
(
    volField<Type> A, 
    const volField<Type>& B
)
{
    std::transform
    (
        A.field_.begin(),
        A.field_.end(),
        B.field_.begin(),
        A.field_.begin(),
        [](Type a, Type b)
        {
            return a * b;
        }
    );
    return std::move(A);
}


template<class Type>
volField<Type> operator*
(
    const volField<double>& s,
    volField<Type> A
)
{

}