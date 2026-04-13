#pragma once

#include <array>
#include <string>
#include <unordered_map>
#include <vector>

namespace caesolver {

struct Node {
    int id = 0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

enum class ElementType {
    Unknown,
    CPS4
};

struct Element {
    int id = 0;
    
    ElementType type = ElementType::Unknown;
    std::array<int, 4> nodeIds = {0, 0, 0, 0};
    int materialId = 0;
};

struct Material {
    int id = 0;
    double E = 210000.0;
    double nu = 0.3;
};

struct BoundaryCondition {
    int nodeId = 0;
    int dir = 0; // 1=x, 2=y
    double value = 0.0;
};

struct Load {
    int nodeId = 0;
    int dir = 0; // 1=x, 2=y
    double value = 0.0;
};

struct Mesh {
    std::vector<Node> nodes;
    std::vector<Element> elements;
    std::unordered_map<int, Material> materials;
    std::vector<BoundaryCondition> boundaryConditions;
    std::vector<Load> loads;
    bool planeStress = true;

    bool isValid() const {
        return !nodes.empty() && !elements.empty() && !materials.empty();
    }
};

} // namespace caesolver
