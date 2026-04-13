#include "InpParser.h"
#include "PostProcessor.h"
#include "Solver.h"
#include <iostream>
#include <string>

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cout << "用法: MyCAESolver <input.inp> [output.bmp]" << std::endl;
        return 1;
    }

    std::string inputPath = argv[1];
    std::string outputPath = (argc >= 3 ? argv[2] : "output.bmp");

    caesolver::Mesh mesh;
    if (!caesolver::parseInpFile(inputPath, mesh)) {
        return 1;
    }

    int dof = 0;
    std::vector<double> K;
    std::vector<double> rhs;
    if (!caesolver::assembleGlobalStiffness(mesh, K, rhs, dof)) {
        return 1;
    }

    if (!caesolver::applyBoundaryConditions(K, rhs, dof, mesh)) {
        return 1;
    }

    std::vector<double> displacements;
    if (!caesolver::solveSymmetricPositiveDefinite(K, rhs, displacements, dof)) {
        return 1;
    }

    auto nodalStress = caesolver::computeNodalStress(mesh, displacements);
    if (!caesolver::writeStressImage(mesh, nodalStress, outputPath)) {
        std::cerr << "图像输出失败: " << outputPath << std::endl;
        return 1;
    }

    std::cout << "计算完成，结果已写入: " << outputPath << std::endl;
    std::cout << "程序运行结束，按任意键退出..." << std::endl;
    std::cin.get();
    return 0;
}
