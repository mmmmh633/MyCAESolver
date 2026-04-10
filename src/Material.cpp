#include "Material.h"

namespace caesolver {

std::array<double, 9> buildPlaneStressD(double E, double nu) {
    double factor = E / (1.0 - nu * nu);
    return {
        factor, factor * nu, 0.0,
        factor * nu, factor, 0.0,
        0.0, 0.0, factor * (1.0 - nu) * 0.5
    };
}

} // namespace caesolver
