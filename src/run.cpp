#include "utility/orthoSquareMesh.h"
#include "utility/Dictionary.h"
#include "incompressible.h"
#include <memory>
#include <filesystem>


int main()
{
    const auto casePath = std::filesystem::path(PROJECT_DIR) / "inputDict.json";
    const Dictionary dict(Dictionary::read(casePath.string()));

    const orthoSquareMesh mesh(dict);

    solvers::incompressible solver(mesh, dict);

    
}