#include "InpParser.h"
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <sstream>

namespace caesolver {

static std::string trim(const std::string& value) {
    size_t begin = value.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) {
        return "";
    }
    size_t end = value.find_last_not_of(" \t\r\n");
    return value.substr(begin, end - begin + 1);
}

static std::string upper(const std::string& value) {
    std::string result = value;
    std::transform(result.begin(), result.end(), result.begin(), [](unsigned char c) { return std::toupper(c); });
    return result;
}

bool parseInpFile(const std::string& path, Mesh& mesh) {
    std::ifstream input(path);
    if (!input.is_open()) {
        std::cerr << "无法打开 inp 文件: " << path << std::endl;
        return false;
    }

    std::string line;
    std::string currentSection;
    int nextMaterialId = 1;
    int currentMaterialId = 1;
    int defaultMaterialId = 1;

    Material defaultMaterial;
    defaultMaterial.id = defaultMaterialId;
    mesh.materials.emplace(defaultMaterialId, defaultMaterial);

    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) {
            continue;
        }

        if (line[0] == '*') {
            currentSection = upper(line);
            if (currentSection.find("*MATERIAL") != std::string::npos) {
                currentMaterialId = nextMaterialId++;
                Material material;
                material.id = currentMaterialId;
                mesh.materials.emplace(material.id, material);
            }
            continue;
        }

        if (currentSection.find("*NODE") != std::string::npos) {
            std::stringstream ss(line);
            Node node;
            char comma;
            ss >> node.id >> comma >> node.x >> comma >> node.y;
            if (ss.fail()) {
                continue;
            }
            node.z = 0.0;
            mesh.nodes.push_back(node);
            continue;
        }

        if (currentSection.find("*ELEMENT") != std::string::npos) {
            std::stringstream ss(line);
            Element element;
            char comma;
            element.type = ElementType::Unknown;
            element.materialId = currentMaterialId;
            ss >> element.id >> comma;
            for (int i = 0; i < 4; ++i) {
                ss >> element.nodeIds[i];
                if (i < 3) {
                    ss >> comma;
                }
            }
            if (!ss.fail()) {
                element.type = ElementType::CPS4;
                mesh.elements.push_back(element);
            }
            continue;
        }

        if (currentSection.find("*ELASTIC") != std::string::npos) {
            if (mesh.materials.empty()) {
                continue;
            }
            std::stringstream ss(line);
            double E = 0.0, nu = 0.0;
            char comma;
            ss >> E >> comma >> nu;
            if (ss.fail()) {
                continue;
            }
            mesh.materials[currentMaterialId].E = E;
            mesh.materials[currentMaterialId].nu = nu;
            continue;
        }

        if (currentSection.find("*BOUNDARY") != std::string::npos) {
            std::stringstream ss(line);
            BoundaryCondition bc;
            char comma;
            ss >> bc.nodeId >> comma >> bc.dir >> comma >> bc.value;
            if (!ss.fail()) {
                mesh.boundaryConditions.push_back(bc);
            }
            continue;
        }

        if (currentSection.find("*CLOAD") != std::string::npos) {
            std::stringstream ss(line);
            Load load;
            char comma;
            ss >> load.nodeId >> comma >> load.dir >> comma >> load.value;
            if (!ss.fail()) {
                mesh.loads.push_back(load);
            }
            continue;
        }
    }

    if (!mesh.isValid()) {
        std::cerr << "Inp 文件解析失败：节点、单元或材料缺失。" << std::endl;
        return false;
    }

    return true;
}

} // namespace caesolver
