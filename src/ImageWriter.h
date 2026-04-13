#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace caesolver {

bool writeBMP(const std::string& path,
              int width,
              int height,
              const std::vector<uint8_t>& pixels);

} // namespace caesolver
