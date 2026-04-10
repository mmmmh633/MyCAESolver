#pragma once

#include "Types.h"
#include <vector>

namespace caesolver {

struct SolverResult {
    std::vector<double> displacements;
    bool success = false;
};

bool assembleGlobalStiffness(const Mesh& mesh,
                             std::vector<double>& K,
                             std::vector<double>& rhs,
                             int& dof);

bool applyBoundaryConditions(std::vector<double>& K,
                             std::vector<double>& rhs,
                             int dof,
                             const Mesh& mesh);

bool solveSymmetricPositiveDefinite(std::vector<double>& K,
                                    const std::vector<double>& rhs,
                                    std::vector<double>& displacements,
                                    int dof);

} // namespace caesolver
