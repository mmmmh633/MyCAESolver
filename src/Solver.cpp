#include "Solver.h"
#include "Element.h"
#include "Types.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <unordered_map>

namespace caesolver {

static inline int index2D(int row, int col, int n) {
    return row * n + col;
}

bool assembleGlobalStiffness(const Mesh& mesh,
                             std::vector<double>& K,
                             std::vector<double>& rhs,
                             int& dof) {
    int nodeCount = static_cast<int>(mesh.nodes.size());
    dof = nodeCount * 2;
    K.assign(dof * dof, 0.0);
    rhs.assign(dof, 0.0);

    std::unordered_map<int, int> nodeIdToIndex;
    nodeIdToIndex.reserve(mesh.nodes.size());
    for (int i = 0; i < nodeCount; ++i) {
        nodeIdToIndex[mesh.nodes[i].id] = i;
    }

    for (const Element& element : mesh.elements) {
        std::array<double, 64> ke;
        auto materialIt = mesh.materials.find(element.materialId);
        if (materialIt == mesh.materials.end()) {
            std::cerr << "元素 " << element.id << " 的材料未找到。" << std::endl;
            return false;
        }
        if (!computeElementStiffness(mesh, element, materialIt->second, ke)) {
            std::cerr << "元素刚度计算失败，元素 ID=" << element.id << std::endl;
            return false;
        }

        std::array<int, 8> globalDofs;
        for (int i = 0; i < 4; ++i) {
            int nodeIndex = nodeIdToIndex[element.nodeIds[i]];
            globalDofs[2 * i] = nodeIndex * 2;
            globalDofs[2 * i + 1] = nodeIndex * 2 + 1;
        }

        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                int row = globalDofs[i];
                int col = globalDofs[j];
                K[index2D(row, col, dof)] += ke[i * 8 + j];
            }
        }
    }

    for (const Load& load : mesh.loads) {
        auto it = nodeIdToIndex.find(load.nodeId);
        if (it != nodeIdToIndex.end()) {
            int index = it->second * 2 + (load.dir - 1);
            if (index >= 0 && index < dof) {
                rhs[index] += load.value;
            }
        }
    }

    return true;
}

bool applyBoundaryConditions(std::vector<double>& K,
                             std::vector<double>& rhs,
                             int dof,
                             const Mesh& mesh) {
    std::unordered_map<int, int> nodeIdToIndex;
    nodeIdToIndex.reserve(mesh.nodes.size());
    for (int i = 0; i < static_cast<int>(mesh.nodes.size()); ++i) {
        nodeIdToIndex[mesh.nodes[i].id] = i;
    }

    for (const BoundaryCondition& bc : mesh.boundaryConditions) {
        auto it = nodeIdToIndex.find(bc.nodeId);
        if (it == nodeIdToIndex.end()) {
            continue;
        }
        int row = it->second * 2 + (bc.dir - 1);
        if (row < 0 || row >= dof) {
            continue;
        }
        for (int col = 0; col < dof; ++col) {
            K[index2D(row, col, dof)] = 0.0;
            K[index2D(col, row, dof)] = 0.0;
        }
        K[index2D(row, row, dof)] = 1.0;
        rhs[row] = bc.value;
    }

    return true;
}

bool solveSymmetricPositiveDefinite(std::vector<double>& K,
                                    const std::vector<double>& rhs,
                                    std::vector<double>& displacements,
                                    int dof) {
    displacements.assign(dof, 0.0);
    std::vector<double> L(K.size(), 0.0);

    for (int i = 0; i < dof; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = K[index2D(i, j, dof)];
            for (int k = 0; k < j; ++k) {
                sum -= L[index2D(i, k, dof)] * L[index2D(j, k, dof)];
            }
            if (i == j) {
                if (sum <= 0.0) {
                    std::cerr << "Cholesky 分解失败：矩阵不是正定的。" << std::endl;
                    return false;
                }
                L[index2D(i, i, dof)] = std::sqrt(sum);
            } else {
                L[index2D(i, j, dof)] = sum / L[index2D(j, j, dof)];
            }
        }
    }

    std::vector<double> y(dof, 0.0);
    for (int i = 0; i < dof; ++i) {
        double sum = rhs[i];
        for (int j = 0; j < i; ++j) {
            sum -= L[index2D(i, j, dof)] * y[j];
        }
        y[i] = sum / L[index2D(i, i, dof)];
    }

    for (int i = dof - 1; i >= 0; --i) {
        double sum = y[i];
        for (int j = i + 1; j < dof; ++j) {
            sum -= L[index2D(j, i, dof)] * displacements[j];
        }
        displacements[i] = sum / L[index2D(i, i, dof)];
    }

    return true;
}

} // namespace caesolver
