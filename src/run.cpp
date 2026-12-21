#include "utility/orthoSquareMesh.h"
#include "utility/Dictionary.h"
#include "incompressible.h"
#include <memory>


int main()
{
    const Dictionary dict(Dictionary::read("inputDict.json"));
    const orthoSquareMesh mesh(dict);

    solvers::incompressible solver(mesh, dict);

    
}