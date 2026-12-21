#include "utility/orthoSquareMesh.h"
#include "utility/Dictionary.h"
#include "incompressible.h"
#include "simpleControl.h"
#include <filesystem>
#include <format>
#include <iostream>


int main()
{
    // PROJECT_DIR is defined in src/CMakeLists.txt, so the case is found
    // no matter which directory the program is started from
    const std::filesystem::path caseDir(PROJECT_DIR);
    const std::filesystem::path resultDir = caseDir / "results";
    std::filesystem::create_directories(resultDir);

    const Dictionary dict(Dictionary::read((caseDir / "inputDict.json").string()));
    const orthoSquareMesh mesh(dict);

    solvers::incompressible solver(mesh, dict);
    simpleControl simple(dict);

    while (simple.loop())
    {
        simple.setResidual("U", solver.momentumPredictor());
        simple.setResidual("p", solver.pressureCorrector());

        if (simple.writeTime())
        {
            solver.write
            (
                (resultDir / std::format("result_{}.csv", simple.iter())).string()
            );
        }
    }

    solver.write((resultDir / "result.csv").string());

    return simple.converged() ? 0 : 1;
}
