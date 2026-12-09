# 梁的 IGA-PINN（T1 直梁、T4 扭转塔）—— MATLAB 版

[English](README.md)

本目录是两个参数化 Timoshenko 梁问题的等几何（IGA）全阶模型和 **IGA-PINN** 代理模型，全部用 MATLAB 实现。

| 算例 | 问题 | 参数 μ | 自由度 | 最好的代理模型（test 集） |
|---|---|---|---|---|
| **T1** | Winkler 地基上的无量纲变截面 Timoshenko 梁，一端固支、一端铰支 | 截面缩比 r、剪切参数 φ̂、地基刚度 k̂、载荷斜率 a | 86 个自由变量 | 能量形式 IGA-PINN：w 误差中位数 7.4e-4 – 8.2e-4（3 个种子），通过判据 G2 |
| **T4** | 高 180 m、椭圆截面沿高度扭转的风载塔，三维 Timoshenko 梁，底部固支 | 总扭转角 ψ、风向 θ、地面粗糙度 z₀ | 105 个（其中 66 个 active） | 能量形式 IGA-PINN：平均能量范数误差 0.29%（3 个种子） |

IGA-PINN 是一个神经网络：输入 μ，输出 B 样条控制点系数 P(μ)。它的损失**不需要标签**，取全阶模型的离散势能 $\Pi(\mathbf P;\mu)=\tfrac12\mathbf P^{\top}\mathbf K(\mu)\mathbf P-\mathbf F(\mu)^{\top}\mathbf P$（能量形式），或者离散弱形式残差 $\mathbf K\mathbf P-\mathbf F$（弱形式）。

## 文档

| 文档 | 内容 |
|---|---|
| [docs/method.zh.md](docs/method.zh.md) | 两个算例共用的方法：能量 → 弱形式 → 离散残差；网络；输出白化；能量损失与弱形式损失及其梯度；评价指标；检查 |
| [docs/T1_straight_beam.zh.md](docs/T1_straight_beam.zh.md) | T1：完整推导、网格与验证、数据、IGA-PINN 细节、结果、Deep Ritz（实验性）、文件索引 |
| [docs/T4_twisted_tower.zh.md](docs/T4_twisted_tower.zh.md) | T4：塔模型、截面与风载、三维弱形式、自由度筛选、IGA-PINN 细节、结果、文件索引 |
| [conventions.md](conventions.md) | T1 的符号、无量纲化、正负号约定、数据文件格式（英文） |

英文原文：`docs/*.md`。英文版是主版本；两者有出入时以英文版为准。

## 目录结构

```
beam-iga-pinn/
  README.md, README.zh.md
  params.json          T1（及 T2）的参数、网格、训练设置；每个数据文件都记录它的 SHA-256
  conventions.md
  docs/                方法、T1、T4（英文 + 中文）
  matlab/
    setupPaths.m       把 cane 和本代码加入路径
    runAllTests.m      运行全部检查并汇总
    +pinn/             与物理无关的网络底座：初始化、前向、手写反传、Adam
    +iga/ +timo/ +beamio/ +util/ +canebase/    T1 全阶 IGA 求解器、数据读写、与 cane 对照
    +beampinn/         T1 IGA-PINN（energy / weak / data / hybrid 四种损失；同一套代码也支持 T2）
    +deepritz/         T1 Deep Ritz（实验性）
    +collocpinn/       T1 配点 PINN（只做过冒烟测试）
    +twist/            T4 项目设置、导出算子、参考解封装
    +weakform/         T4 不形成矩阵的弱形式（K·P、F、R）
    +twistpinn/        T4 IGA-PINN（energy / weak 两种损失）
    scripts/           数据生成、验证研究、训练和评价入口
    tests/             单元测试和训练前检查
  tower/               组内的 T4 塔模型，原样未改（截面、模量、风载、求解器、params.json）
  data/v3_elem/        T1 数据集（train/val/test/extrap/ampfit）、算子、检查数据；T4/ 数据集
  results/
    amp_fit_T1.json    T1 输出映射的振幅系数（训练和评价都要用）
    runs_matlab/       训练好的 T1 网络（energy、weak，种子 0–2）和 metrics.json
    T4/matlab/         训练好的 T4 网络（energy、weak，种子 0–2）、metrics.json、PyTorch 对照数据
    T0_checks.mat, locking.mat   runT0 / runLocking 的输出，测试会读取
```

## 运行环境

- **MATLAB R2025b**（开发和测试所用版本）。工具箱：Optimization（`fminunc`，T1 的 L-BFGS 阶段）、Statistics and Machine Learning（`sobolset`）、Deep Learning（`dlarray` / `dlgradient`，只有 Deep Ritz 用到）。IGA-PINN 网络本身只用普通矩阵和手写反传。
- **cane Multiphysics**（Andreas Apostolatos，TUM；BSD 类许可证），提供 B 样条基函数、节点插入、升阶和 Gauss 积分点。cane **不在**本仓库中。`matlab/setupPaths.m` 按以下顺序查找：
  1. 环境变量 `CANE_PATH`，例如在调用 `setupPaths` 前执行 `setenv('CANE_PATH','D:\src\cane')`；
  2. `<仓库根目录>/third_party/cane`；
  3. 仓库文件夹旁边名为 `cane` 的文件夹。

  用到的函数：`findKnotSpan`、`computeIGABasisFunctionsAndDerivativesForCurve`、`computeBSplineBasisFunctionsAndDerivativesForCurve`、`degreeElevateBSplineCurve`、`knotRefineBSplineCurve`、`knotRefineUniformlyBSplineCurve`、`getGaussPointsAndWeightsOverUnitDomain`、`getBinomialCoefficients`；仅在对照检查中还用到 cane 的二维 Timoshenko/Bernoulli 梁求解器（`isogeometricBeamAnalysis`）和 `equationSystemSolvers`。

## 快速开始

```matlab
setenv('CANE_PATH', 'D:\path\to\cane');          % 如果自动找不到 cane
cd structural-iga/beam-iga-pinn/matlab
runAllTests                                       % 8 项检查，几分钟，应全部 PASS

% T1：在 test 集上评价一个训练好的网络
setupPaths;  b = beampinn.problem('T1');
q = load('../results/runs_matlab/t1_energy_s0/model.mat');
r = beampinn.evaluate(struct('b',b,'net',q.net,'p',q.p), 'test');
fprintf('w median %.2e, max %.2e\n', r.w.median, r.w.max)    % 8.24e-04, 3.43e-03

% T4：所有训练好的网络（MATLAB 和 PyTorch 权重）在 test 集上的误差
addpath scripts;  T4pinnEvaluate

% 训练（单线程）
pinnTrainAll('T1', {'energy'}, 0)                 % 约 20 分钟；已存在的运行会跳过
T4pinnTrain({'energy',0})                         % 约 2–3 分钟；会覆盖 results/T4/matlab/energy_seed0.*
```

`runAllTests` 已在本仓库的这份副本上运行过（MATLAB R2025b，Windows）：8/8 PASS。仓库里没有 24 MB 的 T1 Python 对照数据，所以 `test_beampinn` 改用有限差分检查 T1 的损失梯度，不再与 PyTorch 对照。

## 未包含的内容

- IGA-PINN 的 PyTorch 实现（MATLAB 版移植时对照的参考实现），以及纯数据网络和高斯过程基线。
- T2（无拉地基）的数据和训练结果；`+beampinn`、`+timo` 中的代码支持 T2。
- 细网格参考解（`ref_T1_*`，可用 `scripts/genReference.m` 重新生成）和 T1 的 PyTorch 对照数据。
- 训练好的 Deep Ritz 模型（正式训练中途停止，见 T1 文档第 4 节）。

## 致谢

- `tower/` 中的 T4 塔模型，以及 T1 求解器沿用的单元循环（`tower/solveStraightTimoshenkoBeam.m`），由 AFEM Lab 结构组（TUM，2026/27 冬季学期）编写。
- 本代码包含 cane Multiphysics 技术（© 2016 Andreas Apostolatos，TUM 结构分析教研室），作为外部依赖使用。
- 课程：TUM Advanced Finite Element Methods Lab，授课教师 Andreas Apostolatos。
