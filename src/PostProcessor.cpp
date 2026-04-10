#include "PostProcessor.h"
#include "ImageWriter.h"
#include "Material.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace caesolver {

static inline int findNodeIndex(const Mesh& mesh, int nodeId) {
    for (int i = 0; i < static_cast<int>(mesh.nodes.size()); ++i) {
        if (mesh.nodes[i].id == nodeId) {
            return i;
        }
    }
    return -1;
}

static void shapeDerivatives(double xi, double eta, std::array<double, 4>& dNdxi, std::array<double, 4>& dNdeta) {
    dNdxi[0] = -0.25 * (1.0 - eta);
    dNdxi[1] =  0.25 * (1.0 - eta);
    dNdxi[2] =  0.25 * (1.0 + eta);
    dNdxi[3] = -0.25 * (1.0 + eta);

    dNdeta[0] = -0.25 * (1.0 - xi);
    dNdeta[1] = -0.25 * (1.0 + xi);
    dNdeta[2] =  0.25 * (1.0 + xi);
    dNdeta[3] =  0.25 * (1.0 - xi);
}

static bool computeJacobian(const std::array<double, 4>& dNdxi,
                            const std::array<double, 4>& dNdeta,
                            const std::array<Node, 4>& nodes,
                            std::array<double, 4>& J,
                            double& detJ) {
    J = {0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < 4; ++i) {
        J[0] += dNdxi[i] * nodes[i].x;
        J[1] += dNdxi[i] * nodes[i].y;
        J[2] += dNdeta[i] * nodes[i].x;
        J[3] += dNdeta[i] * nodes[i].y;
    }
    detJ = J[0] * J[3] - J[1] * J[2];
    return detJ > 1e-12;
}

static void invertJacobian(const std::array<double, 4>& J,
                           double detJ,
                           std::array<double, 4>& invJ) {
    invJ[0] =  J[3] / detJ;
    invJ[1] = -J[1] / detJ;
    invJ[2] = -J[2] / detJ;
    invJ[3] =  J[0] / detJ;
}

static void buildBMatrix(const std::array<double, 4>& dNdx,
                         const std::array<double, 4>& dNdy,
                         std::array<double, 24>& B) {
    B.fill(0.0);
    for (int i = 0; i < 4; ++i) {
        B[0 * 8 + 2 * i + 0] = dNdx[i];
        B[1 * 8 + 2 * i + 1] = dNdy[i];
        B[2 * 8 + 2 * i + 0] = dNdy[i];
        B[2 * 8 + 2 * i + 1] = dNdx[i];
    }
}

std::vector<StressState> computeNodalStress(const Mesh& mesh,
                                            const std::vector<double>& displacements) {
    std::vector<StressState> stress(mesh.nodes.size());
    std::vector<int> count(mesh.nodes.size(), 0);

    for (const Element& element : mesh.elements) {
        auto materialIt = mesh.materials.find(element.materialId);
        if (materialIt == mesh.materials.end()) {
            continue;
        }

        std::array<Node, 4> nodes;
        std::array<double, 8> u;
        for (int i = 0; i < 4; ++i) {
            int nodeIndex = findNodeIndex(mesh, element.nodeIds[i]);
            if (nodeIndex < 0) {
                return stress;
            }
            nodes[i] = mesh.nodes[nodeIndex];
            u[2 * i] = displacements[nodeIndex * 2];
            u[2 * i + 1] = displacements[nodeIndex * 2 + 1];
        }

        std::array<double, 4> dNdxi;
        std::array<double, 4> dNdeta;
        double xi = 0.0;
        double eta = 0.0;
        shapeDerivatives(xi, eta, dNdxi, dNdeta);
        std::array<double, 4> J;
        double detJ = 0.0;
        if (!computeJacobian(dNdxi, dNdeta, nodes, J, detJ)) {
            continue;
        }
        std::array<double, 4> invJ;
        invertJacobian(J, detJ, invJ);

        std::array<double, 4> dNdx;
        std::array<double, 4> dNdy;
        for (int i = 0; i < 4; ++i) {
            dNdx[i] = invJ[0] * dNdxi[i] + invJ[1] * dNdeta[i];
            dNdy[i] = invJ[2] * dNdxi[i] + invJ[3] * dNdeta[i];
        }

        std::array<double, 24> B;
        buildBMatrix(dNdx, dNdy, B);
        auto D = buildPlaneStressD(materialIt->second.E, materialIt->second.nu);

        std::array<double, 3> eps = {0.0, 0.0, 0.0};
        for (int p = 0; p < 3; ++p) {
            for (int j = 0; j < 8; ++j) {
                eps[p] += B[p * 8 + j] * u[j];
            }
        }

        StressState s;
        s.sxx = D[0] * eps[0] + D[1] * eps[1];
        s.syy = D[3] * eps[0] + D[4] * eps[1];
        s.sxy = D[5] * eps[2];

        for (int i = 0; i < 4; ++i) {
            int nodeIndex = findNodeIndex(mesh, element.nodeIds[i]);
            if (nodeIndex >= 0) {
                stress[nodeIndex].sxx += s.sxx;
                stress[nodeIndex].syy += s.syy;
                stress[nodeIndex].sxy += s.sxy;
                count[nodeIndex] += 1;
            }
        }
    }

    for (int i = 0; i < static_cast<int>(stress.size()); ++i) {
        if (count[i] > 0) {
            stress[i].sxx /= static_cast<double>(count[i]);
            stress[i].syy /= static_cast<double>(count[i]);
            stress[i].sxy /= static_cast<double>(count[i]);
        }
    }

    return stress;
}

static std::array<uint8_t, 3> mapStressToColor(double value, double minValue, double maxValue) {
    if (value < minValue) {
        value = minValue;
    }
    if (value > maxValue) {
        value = maxValue;
    }
    double normalized = (value - minValue) / std::max(1e-9, maxValue - minValue);
    uint8_t r = static_cast<uint8_t>(std::min(255.0, normalized * 255.0));
    uint8_t g = static_cast<uint8_t>(std::min(255.0, (1.0 - std::fabs(normalized - 0.5) * 2.0) * 255.0));
    uint8_t b = static_cast<uint8_t>(std::min(255.0, (1.0 - normalized) * 255.0));
    return {r, g, b};
}

bool writeStressImage(const Mesh& mesh,
                      const std::vector<StressState>& nodalStress,
                      const std::string& path) {
    if (mesh.nodes.empty() || nodalStress.size() != mesh.nodes.size()) {
        return false;
    }

    double xmin = std::numeric_limits<double>::infinity();
    double ymin = std::numeric_limits<double>::infinity();
    double xmax = -std::numeric_limits<double>::infinity();
    double ymax = -std::numeric_limits<double>::infinity();

    for (const Node& node : mesh.nodes) {
        xmin = std::min(xmin, node.x);
        ymin = std::min(ymin, node.y);
        xmax = std::max(xmax, node.x);
        ymax = std::max(ymax, node.y);
    }
    if (xmax <= xmin || ymax <= ymin) {
        return false;
    }

    double minStress = std::numeric_limits<double>::infinity();
    double maxStress = -std::numeric_limits<double>::infinity();
    for (const StressState& stress : nodalStress) {
        double value = stress.vonMises();
        minStress = std::min(minStress, value);
        maxStress = std::max(maxStress, value);
    }
    if (minStress == maxStress) {
        maxStress = minStress + 1.0;
    }

    const int width = 800;
    const int height = 800;
    std::vector<uint8_t> pixels(width * height * 3, 255);

    auto mapToPixel = [&](double x, double y) {
        int px = static_cast<int>((x - xmin) / (xmax - xmin) * (width - 1));
        int py = static_cast<int>((y - ymin) / (ymax - ymin) * (height - 1));
        py = height - 1 - py;
        return std::pair<int, int>(px, py);
    };

    for (const Element& element : mesh.elements) {
        double avgValue = 0.0;
        for (int i = 0; i < 4; ++i) {
            int index = findNodeIndex(mesh, element.nodeIds[i]);
            if (index >= 0) {
                avgValue += nodalStress[index].vonMises();
            }
        }
        avgValue *= 0.25;
        auto color = mapStressToColor(avgValue, minStress, maxStress);

        double exmin = std::numeric_limits<double>::infinity();
        double eymin = std::numeric_limits<double>::infinity();
        double exmax = -std::numeric_limits<double>::infinity();
        double eymax = -std::numeric_limits<double>::infinity();
        for (int i = 0; i < 4; ++i) {
            int index = findNodeIndex(mesh, element.nodeIds[i]);
            if (index >= 0) {
                exmin = std::min(exmin, mesh.nodes[index].x);
                eymin = std::min(eymin, mesh.nodes[index].y);
                exmax = std::max(exmax, mesh.nodes[index].x);
                eymax = std::max(eymax, mesh.nodes[index].y);
            }
        }
        auto [x0, y0] = mapToPixel(exmin, eymin);
        auto [x1, y1] = mapToPixel(exmax, eymax);
        int xminPx = std::clamp(std::min(x0, x1), 0, width - 1);
        int xmaxPx = std::clamp(std::max(x0, x1), 0, width - 1);
        int yminPx = std::clamp(std::min(y0, y1), 0, height - 1);
        int ymaxPx = std::clamp(std::max(y0, y1), 0, height - 1);
        for (int py = yminPx; py <= ymaxPx; ++py) {
            for (int px = xminPx; px <= xmaxPx; ++px) {
                int index = (py * width + px) * 3;
                pixels[index + 0] = color[2];
                pixels[index + 1] = color[1];
                pixels[index + 2] = color[0];
            }
        }
    }

    for (int i = 0; i < static_cast<int>(mesh.nodes.size()); ++i) {
        auto [px, py] = mapToPixel(mesh.nodes[i].x, mesh.nodes[i].y);
        for (int dy = -2; dy <= 2; ++dy) {
            for (int dx = -2; dx <= 2; ++dx) {
                int xx = std::clamp(px + dx, 0, width - 1);
                int yy = std::clamp(py + dy, 0, height - 1);
                int index = (yy * width + xx) * 3;
                pixels[index + 0] = 0;
                pixels[index + 1] = 0;
                pixels[index + 2] = 0;
            }
        }
    }

    return writeBMP(path, width, height, pixels);
}

} // namespace caesolver
