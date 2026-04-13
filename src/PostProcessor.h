#pragma once

#include "Types.h"
#include <cmath>
#include <string>
#include <vector>

namespace caesolver {

struct StressState {
    double sxx = 0.0;
    double syy = 0.0;
    double sxy = 0.0;

    double vonMises() const {
        double a = sxx - syy;
        return std::sqrt(0.5 * a * a + 3.0 * sxy * sxy + sxx * syy);
    }
};

std::vector<StressState> computeNodalStress(const Mesh& mesh,
                                            const std::vector<double>& displacements);

bool writeStressImage(const Mesh& mesh,
                      const std::vector<StressState>& nodalStress,
                      const std::string& path);

} // namespace caesolver
