# MyCAESolver

个人全流程CAE求解器开发（不含前处理）

## 项目内容

这个项目包含一个简单的 C++ CAE 求解器，功能包括：

- 解析 ABAQUS `.inp` 输入文件
- 支持 2D 4 节点平面应力/应变四边形单元
- 线弹性材料本构
- 单元刚度矩阵计算、全局刚度矩阵组装
- 密集矩阵直接求解（Cholesky 分解）
- 节点平均应力磨平
- 直接输出应力可视化图像（BMP）

## 目录结构

- `src/` — 源代码
- `examples/` — 简单测试 `inp` 文件
- `CMakeLists.txt` — CMake 构建脚本

## 构建与运行

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

运行示例：

```bash
MyCAESolver.exe ..\\examples\\simple_square.inp output.bmp
```

结果将生成 `output.bmp`，可以使用常见图像查看工具打开。

## 说明

当前框架已实现求解流程核心模块，后续可以继续扩展：

- 更完善的 ABAQUS inp 解析器
- 稀疏矩阵存储与直接求解器
- 迭代求解器（CG / PCG）
- 更精细的应力可视化输出
