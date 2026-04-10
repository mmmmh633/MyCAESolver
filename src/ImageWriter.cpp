#include "ImageWriter.h"
#include <cstdint>
#include <fstream>
#include <vector>

namespace caesolver {

bool writeBMP(const std::string& path,
              int width,
              int height,
              const std::vector<uint8_t>& pixels) {
    if (width <= 0 || height <= 0 || pixels.size() != static_cast<size_t>(width * height * 3)) {
        return false;
    }

    int rowSize = (width * 3 + 3) & ~3;
    int imageSize = rowSize * height;
    int fileSize = 54 + imageSize;

    std::vector<uint8_t> header(54, 0);
    header[0] = 'B';
    header[1] = 'M';
    header[2] = static_cast<uint8_t>(fileSize & 0xFF);
    header[3] = static_cast<uint8_t>((fileSize >> 8) & 0xFF);
    header[4] = static_cast<uint8_t>((fileSize >> 16) & 0xFF);
    header[5] = static_cast<uint8_t>((fileSize >> 24) & 0xFF);
    header[10] = 54;
    header[14] = 40;
    header[18] = static_cast<uint8_t>(width & 0xFF);
    header[19] = static_cast<uint8_t>((width >> 8) & 0xFF);
    header[20] = static_cast<uint8_t>((width >> 16) & 0xFF);
    header[21] = static_cast<uint8_t>((width >> 24) & 0xFF);
    header[22] = static_cast<uint8_t>(height & 0xFF);
    header[23] = static_cast<uint8_t>((height >> 8) & 0xFF);
    header[24] = static_cast<uint8_t>((height >> 16) & 0xFF);
    header[25] = static_cast<uint8_t>((height >> 24) & 0xFF);
    header[26] = 1;
    header[28] = 24;

    std::ofstream output(path, std::ios::binary);
    if (!output.is_open()) {
        return false;
    }

    output.write(reinterpret_cast<const char*>(header.data()), header.size());
    std::vector<uint8_t> row(rowSize);

    for (int y = height - 1; y >= 0; --y) {
        std::fill(row.begin(), row.end(), 0);
        for (int x = 0; x < width; ++x) {
            int srcIndex = (y * width + x) * 3;
            int dstIndex = x * 3;
            row[dstIndex + 0] = pixels[srcIndex + 2];
            row[dstIndex + 1] = pixels[srcIndex + 1];
            row[dstIndex + 2] = pixels[srcIndex + 0];
        }
        output.write(reinterpret_cast<const char*>(row.data()), row.size());
    }

    return true;
}

} // namespace caesolver
