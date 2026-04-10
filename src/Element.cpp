#include "Element.h"
#include "Material.h"
#include <array>
#include <cmath>
#include <algorithm>

namespace caesolver {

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

bool computeElementStiffness(const Mesh& mesh,
                             const Element& element,
                             const Material& material,
                             std::array<double, 64>& ke) {
    if (element.type != ElementType::CPS4) {
        return false;
    }

    std::array<Node, 4> nodes;
    for (int i = 0; i < 4; ++i) {
        auto it = std::find_if(mesh.nodes.begin(), mesh.nodes.end(), [&](const Node& n) {
            return n.id == element.nodeIds[i];
        });
        if (it == mesh.nodes.end()) {
            return false;
        }
        nodes[i] = *it;
    }

    auto D = buildPlaneStressD(material.E, material.nu);
    ke.fill(0.0);

    constexpr std::array<double, 2> gp = { -0.57735026919, 0.57735026919 };
    constexpr std::array<double, 2> gw = { 1.0, 1.0 };

    for (int ix = 0; ix < 2; ++ix) {
        for (int iy = 0; iy < 2; ++iy) {
            double xi = gp[ix];
            double eta = gp[iy];
            std::array<double, 4> dNdxi;
            std::array<double, 4> dNdeta;
            shapeDerivatives(xi, eta, dNdxi, dNdeta);

            std::array<double, 4> J;
            double detJ = 0.0;
            if (!computeJacobian(dNdxi, dNdeta, nodes, J, detJ)) {
                return false;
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

            std::array<double, 64> BtDB;
            BtDB.fill(0.0);
            for (int i = 0; i < 8; ++i) {
                for (int j = 0; j < 8; ++j) {
                    double sum = 0.0;
                    for (int p = 0; p < 3; ++p) {
                        for (int q = 0; q < 3; ++q) {
                            sum += B[p * 8 + i] * D[p * 3 + q] * B[q * 8 + j];
                        }
                    }
                    BtDB[i * 8 + j] = sum;
                }
            }

            double weight = gw[ix] * gw[iy] * detJ;
            for (int i = 0; i < 64; ++i) {
                ke[i] += BtDB[i] * weight;
            }
        }
    }

    return true;
}

} // namespace caesolver
