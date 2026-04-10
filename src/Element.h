#pragma once

#include "Types.h"
#include <array>

namespace caesolver {

bool computeElementStiffness(const Mesh& mesh,
                             const Element& element,
                             const Material& material,
                             std::array<double, 64>& ke);

} // namespace caesolver
