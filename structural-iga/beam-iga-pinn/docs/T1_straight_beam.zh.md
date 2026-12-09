# T1：Winkler 地基上的变截面 Timoshenko 梁

[English](T1_straight_beam.md) · 共用方法：[method.zh.md](method.zh.md) · 另一个算例：[T4 扭转塔](T4_twisted_tower.zh.md)

（英文版为主版本，本文为中文翻译。）路径相对于 `structural-iga/beam-iga-pinn/`。符号与正负号约定见 [`conventions.md`](../conventions.md)，全部参数见 [`params.json`](../params.json)。

## 1. 问题

无量纲平面 Timoshenko 梁（长度 $L=1$，坐标 $\xi\in[0,1]$），放在双向 Winkler 地基上。

| 项目 | 定义 |
|---|---|
| 截面因子 | $\bar a(\xi) = 1-(1-r)\,\xi$（线性变截面，$r$ 为末端与起端截面高度之比） |
| 弯曲刚度 | $e(\xi) = \bar a^3$ |
| 剪切刚度 | $\bar a/\hat\phi$ |
| 地基 | 双向（既能拉也能压），刚度 $\hat k$ |
| 载荷 | $q(\xi) = 1 + a\,\xi$，向下（指向地基）为正 |
| 支座 | $\xi=0$ 固支（$w=\theta=0$），$\xi=1$ 铰支（$w=0$） |

正负号约定：$w$ 和 $q$ 向下为正；$\gamma = w'-\theta$，所以 $\theta$ 是弯曲转角；输出弯矩 $M = -e\,\theta'$；剪力 $V = (\bar a/\hat\phi)(w'-\theta)$。

**参数** $\mu = (r,\hat\phi,\hat k,a)$：

| 参数 | 范围 | 抽样 |
|---|---|---|
| $r$ | [0.4, 1] | 均匀 |
| $\hat\phi$（剪切参数） | [1e-3, 0.16] | 对数均匀 |
| $\hat k$（地基刚度） | [10, 1e5] | 对数均匀 |
| $a$（载荷斜率） | [0, 1] | 均匀 |

**主要难点。** 地基刚、梁的剪切柔时，两端会出现很薄的剪切边界层，厚度约 $\sqrt{\bar a/(\hat\phi\hat k)}$，最薄约 0.008。均匀 32 个单元（$p=4$）在角点 $(\hat\phi,\hat k) = (0.16, 10^5)$ 处最大剪力误差达 22%。

## 2. 全阶模型

### 2.1 能量、弱形式与自然边界条件

**第 1 步：能量泛函。**

$$
\Pi[w,\theta;\mu] = \int_0^1\Bigl[\tfrac12\,e\,(\theta')^2 + \tfrac12\,\frac{\bar a}{\hat\phi}\,(w'-\theta)^2 + \tfrac12\,\hat k\,w^2 - q\,w\Bigr]\mathrm d\xi .
$$

四项依次是弯曲应变能、剪切应变能、地基弹性能和载荷功。推导中记 $M_e = e\,\theta'$（即 `residualBatch.m` 中的变量 `M`；输出弯矩为 $-M_e$），$V = \frac{\bar a}{\hat\phi}(w'-\theta)$。

**第 2 步：一阶变分 = 弱形式。** 对所有满足 $v(0)=\eta(0)=v(1)=0$ 的检验函数 $(v,\eta)$：

$$
\delta\Pi = \int_0^1\Bigl[e\,\theta'\,\eta' + \frac{\bar a}{\hat\phi}(w'-\theta)(v'-\eta) + \hat k\,w\,v - q\,v\Bigr]\mathrm d\xi = 0 .
$$

分部积分后剩下边界项 $[M_e\,\eta + V\,v]_0^1$。$\xi=0$ 处 $v=\eta=0$；$\xi=1$ 处 $v=0$ 但 $\eta$ 任意，所以 $M_e(1)=0$：**铰支端的零弯矩是自然边界条件**，由弱形式自动满足。

**第 3 步：B 样条离散。** $w=\sum_i N^w_i P^w_i$（5 次），$\theta=\sum_j N^\theta_j P^\theta_j$（4 次），用同一组节点（"混合阶"：$\theta$ 低一次，使 $w'-\theta$ 能精确为零，单元不发生剪切锁定；见 `tests/test_locking.m`、`scripts/runLocking.m`）。在 Gauss 点 $g$ 上：

$$
w_g = (\mathbf B_0\mathbf P^w)_g,\quad w'_g = (\mathbf B_1\mathbf P^w)_g,\quad \theta_g = (\mathbf C_0\mathbf P^\theta)_g,\quad \theta'_g = (\mathbf C_1\mathbf P^\theta)_g .
$$

`B0、B1、C0、C1` 和 Gauss 权重 `wq`（下文记作 $W_g$）由 `+iga/operators.m` 生成。

**第 4 步：离散能量。**

$$
\Pi(\mathbf P;\mu) = \sum_g W_g\Bigl[\tfrac12 M_{e,g}\,\theta'_g + \tfrac12 V_g\,(w'_g-\theta_g) + \tfrac12\hat k\,w_g^2 - q_g\,w_g\Bigr]
$$

```matlab
% +beampinn/residualBatch.m
V = f.a./f.phi.*(dw - th);  M = f.e.*dth;
Pi = (0.5*M.*dth + 0.5*V.*(dw - th) + 0.5*f.k.*wp.^2 - f.q.*w)*o.wq;
```

（T1 中 `wp = w`；无拉地基的 T2 用 `max(w,0)`。）

**第 5 步：离散驻值条件 = 离散弱形式。** 对控制点求导，即以每个基函数为检验函数：

$$
\frac{\partial\Pi}{\partial\mathbf P^w} = \sum_g W_g\bigl[V_g\,\mathbf B_{1,g} + (\hat k\,w_g - q_g)\,\mathbf B_{0,g}\bigr],\qquad
\frac{\partial\Pi}{\partial\mathbf P^\theta} = \sum_g W_g\bigl[M_{e,g}\,\mathbf C_{1,g} - V_g\,\mathbf C_{0,g}\bigr].
$$

$\Pi$ 是 $\mathbf P$ 的二次函数，所以上式等于 $\mathbf K(\mu)\mathbf P-\mathbf F(\mu)$，其中

$$
\mathbf K = \sum_g W_g\Bigl[e_g\,\mathbf C_{1,g}^{\top}\mathbf C_{1,g} + \frac{\bar a_g}{\hat\phi}\,\mathbf b_g^{\top}\mathbf b_g + \hat k\,\mathbf B_{0,g}^{\top}\mathbf B_{0,g}\Bigr],\quad
\mathbf b_g = [\,\mathbf B_{1,g},\,-\mathbf C_{0,g}\,],\quad
\mathbf F = \sum_g W_g\,q_g\,[\,\mathbf B_{0,g},\,\mathbf 0\,]^{\top}
$$

（第一项只作用于 $\theta$ 块，第三项只作用于 $w$ 块）：

```matlab
% +beampinn/residualBatch.m
R = [(W.*V)*o.B1 + (W.*(f.k.*wp.*dp - f.q))*o.B0, (W.*M)*o.C1 - (W.*V)*o.C0];
```

`+beampinn/residualElem.m` 用教科书写法逐单元计算同一个残差（应变 → 内力 → 用局部基函数检验）；`tests/test_beampinn.m` 检查两者都与 `timo.assembleElem` 组装的矩阵一致。

### 2.2 网格与支座

- **端部加密网格**（`+iga/breaks.m`，`params.json → discretization.T1`）：两端第一个单元 $h_0 = 2\times10^{-3}$，向内每个单元乘 1.25，直到 $\xi=0.2$；中间 10 个均匀单元。共 40 个单元，每单元 6 个 Gauss 点，**86 个自由控制点**。
- **支座**（`+timo/bc.m`）：嵌入矩阵 $\mathbf S$（代码中为 `T`）删去 $P^w_1$、$P^\theta_1$（0 端固支）和 $P^w_n$（1 端铰支）。自由度排列：$\mathbf P = [\mathbf P^w;\mathbf P^\theta]$。
- **组装**（`+timo/elemGrid.m`、`+timo/assembleElem.m`）沿用组内求解器 `tower/solveStraightTimoshenkoBeam.m` 的写法：单元和 Gauss 点两层循环、cane 的基函数和节点插入、局部 B 矩阵、`K(loc,loc) += Ke*w`。

### 2.3 全阶模型的验证

| 检查 | 内容 | 结果 | 代码 |
|---|---|---|---|
| T0 | 悬臂梁、简支梁解析解，锁定测试 | 通过 | `scripts/runT0.m`、`scripts/runLocking.m`、`tests/test_T0.m`、`tests/test_locking.m` |
| cane 对照 | 同一问题用 cane 自带的 Timoshenko 单元求解 | 一致 | `scripts/runCaneBaseline.m`、`+canebase/` |
| G-mesh-a | 参考网格（448 单元，$p=5$）再二分一次：所有 QoI 变化 < 1e-9 | 通过 | `scripts/runT1Convergence.m` |
| G-mesh-b | 参考网格与 `bvp5c`（RelTol 1e-10）在 3 个点对比：< 1e-7 | 通过（最大 5.9e-9） | 同上 |
| G-mesh-c | 生产网格与参考网格在 16 个角点 + 中心点对比：所有 QoI < 1e-4 | 通过（最大 2.2e-5） | 同上 |

在 200 个 test 样本上，生产网格与参考网格的 QoI 最大相差 1.8e-5（`scripts/genReference.m`）。下文的网络误差（中位数约 6e-4 到 5e-3）比它大一到两个数量级，所以网格不会限制比较。

在中心点 $(0.7, 0.01265, 100, 0.5)$ 附近的参数扫描（`scripts/runT1Sweeps.m`）表明，$\hat k$ 对所有 QoI 的影响最大（在 $(\hat\phi,\hat k)$ 二维图上，最大剪力从 $10^{-2.0}$ 变到 $10^{-0.14}$）。这就是网络的输出映射要单独处理 $\hat k$ 的原因（第 3.3 节）。

### 2.4 数据

由 `scripts/genDataset.m` 生成（全部在 `data/v3_elem/`，MAT v7，每个文件的 `meta` 里含 `params.json` 的 SHA-256）：

| 文件 | 样本数 | 抽样（种子） | 用途 |
|---|---:|---|---|
| `ds_T1_train_N{20,50,100,200,500}_v2.mat` | 20–500 | LHS（0 + N） | 带标签的基线；物理损失不用 |
| `ds_T1_val_v2.mat` | 50 | LHS（1001） | 训练中选模型 |
| `ds_T1_test_v2.mat` | 200 | LHS（2002） | 只用于最终评价 |
| `ds_T1_extrap_v2.mat` | 50 | 至少一个参数超出范围，最多 15%（3003） | 外推 |
| `ds_T1_ampfit_v2.mat` | 50 | LHS（4004） | 只用于拟合振幅 $s(\mu)$ |
| `operators_T1_p5_grad40_ng6.mat`、`check_T1.mat` | | | 基函数矩阵；S0 检查数据（`scripts/exportOperators.m`、`scripts/genChecks.m`） |

每个数据集含 `MU`（$N\times4$）、完整控制点向量 `P` 和 QoI。448 单元网格上的参考解（`ref_T1_*`，10 MB）不在仓库中，可用 `scripts/genReference.m` 重新生成。

## 3. T1 的 IGA-PINN

调用链：

```
scripts/pinnTrainAll.m
 └ beampinn.train                    Adam 30000 步 + L-BFGS（fminunc）至多 1000 次迭代
    ├ beampinn.problem               生产网格（beamio.prodOps）
    ├ beampinn.param                 输出映射 Q0、nu、kbar（方案 E）
    ├ beampinn.loss                  energy / weak / data / hybrid
    │  ├ beampinn.predict → normalize, amplitude, pinn.forward
    │  ├ beampinn.fields             Gauss 点上的截面 a、e 和载荷 q
    │  ├ beampinn.residualBatch      R 和 Pi
    │  ├ beampinn.applyK             K 乘向量（弱形式梯度）
    │  └ pinn.backward
    └ beampinn.errors                验证误差，保留最好的权重
beampinn.evaluate                    test / 外推集
```

### 3.1 输入

`+beampinn/normalize.m`：按参数范围把 $(r,\ \log_{10}\hat\phi,\ \log_{10}\hat k,\ a)$ 映射到 $[-1,1]^4$。

### 3.2 网络

4 → 128 → 128 → 128 → 128 → 86，隐藏层 tanh，输出线性；末层用 $\mathcal N(0, 0.001^2)$ 初始化（`params.json → iga_pinn.net`）。

### 3.3 输出映射：考虑地基的基（方案 E）

$\hat k$ 跨四个数量级，一个固定的白化矩阵不够用。在参考点 $\mu_{\rm ref} = (0.7, 0.01265, 100, 0.5)$，把自由自由度上的刚度拆成与 $\hat k$ 无关的部分和地基部分：

$$
\mathbf K(\mu)\approx\bar{\mathbf K}_0 + \hat k\,\bar{\mathbf M},\qquad \bar{\mathbf K} = \bar{\mathbf K}_0 + \bar k\,\bar{\mathbf M},\quad \bar k = 100,
$$

其中 $\bar{\mathbf M} = \mathbf S^{\top}\,\mathrm{blkdiag}(\mathbf B_0^{\top}\mathrm{diag}(W)\mathbf B_0,\ \mathbf 0)\,\mathbf S$（地基"质量"矩阵）。求解广义特征问题（`+timo/precond_basis.m`）：

$$
\bar{\mathbf K} = \mathbf R_c^{\top}\mathbf R_c,\quad \mathbf R_c^{-\top}\bar{\mathbf M}\mathbf R_c^{-1} = \mathbf U\,\mathrm{diag}(\nu)\,\mathbf U^{\top},\quad \boldsymbol\Phi = \mathbf R_c^{-1}\mathbf U
\ \Longrightarrow\ \boldsymbol\Phi^{\top}\bar{\mathbf K}\boldsymbol\Phi = \mathbf I,\ \ \boldsymbol\Phi^{\top}\bar{\mathbf M}\boldsymbol\Phi = \mathrm{diag}(\nu).
$$

于是

$$
\boldsymbol\Phi^{\top}\mathbf K(\hat k)\,\boldsymbol\Phi \approx \mathbf I + (\hat k-\bar k)\,\mathrm{diag}(\nu),
$$

再乘对角缩放 $\boldsymbol\Lambda(\mu) = \mathrm{diag}\bigl(1/\sqrt{1+(\hat k-\bar k)\nu_i}\bigr)$（代码中为 `c.D`）就近似回到 $\mathbf I$。**这在 $\hat k$ 方向上是精确的**，在 $r$、$\hat\phi$、$a$ 方向上是近似的。输出映射为

$$
\mathbf P = s(\mu)\,\mathbf S\,\boldsymbol\Phi\,\boldsymbol\Lambda(\mu)\,\mathbf z,
\qquad
s(\mu) = \frac{1}{185+\hat k}\,\exp\bigl(\mathbf c^{\top}\mathbf f(\mu)\bigr),\quad \mathbf f = [1,\ r,\ \log_{10}\hat\phi,\ \log_{10}\hat k,\ a],
$$

```matlab
% +beampinn/predict.m
c.s = beampinn.amplitude(b, mu, p.amp, p.coef);
c.D = 1./sqrt(1 + (mu(:,3) - p.kbar).*p.nu');
P = ((z.*c.D)*p.Q0'.*c.s)*b.T';
```

对数线性振幅修正的 5 个系数 $\mathbf c$（`results/amp_fit_T1.json`）是用 **50 个独立的全阶解**（`ds_T1_ampfit`，种子 4004，不用于验证和测试）拟合的。所以严格地说，T1 用了 50 个全阶解来确定输出尺度，但损失本身不含标签。`+beampinn/param.m` 还提供方案 A（$\bar{\mathbf K}$ 的特征基），以及 T2 用的考虑接触的方案 `Achi`/`Echi`。

### 3.4 损失

实现在 `+beampinn/loss.m`（推导见 [method.zh.md 第 5 节](method.zh.md#5-两种损失能量形式与弱形式)）。记 $\mathbf Q = \mathbf S\boldsymbol\Phi\boldsymbol\Lambda$：

| mode | 批量损失 | 对 $\mathbf P$ 的梯度 |
|---|---|---|
| `'energy'` | $\frac1B\sum_b \Pi_b/s_b^2$ | $\mathbf R/(Bs^2)$ |
| `'weak'` | $\frac1B\sum_b \lVert\boldsymbol\Lambda\,\boldsymbol\Phi^{\top}\mathbf S^{\top}\mathbf R_b\rVert^2/s_b^2$ | $2\,\mathbf K\,\mathbf S\boldsymbol\Phi\boldsymbol\Lambda\,\mathbf r_w/(Bs^2)$，经 `applyK` |
| `'data'` | 白化坐标下、带标签训练集上的均方误差 | （仅用于基线） |
| `'hybrid'` | 能量 + $\beta\cdot$ 数据 | （下文结果未使用） |

```matlab
% +beampinn/loss.m，弱形式分支
[R, chi] = beampinn.residualBatch(b, f, P);
r = ((R*b.T)*p.Q0).*c.D;                       % r_w = Lambda Phi' S' R（每行一个样本）
val = mean(sum(r.^2,2)./s.^2);
dP = beampinn.applyK(b, f, chi, ((r.*c.D)*p.Q0')*b.T').*(2./(B*s.^2));
% 两个分支共用：链式法则 P -> z，然后反传
grad = pinn.backward(m.net, c.A, (((dP*b.T).*s)*p.Q0).*c.D);
```

当只有 $\hat k$ 与 $\mu_{\rm ref}$ 不同时，$\boldsymbol\Phi\boldsymbol\Lambda^2\boldsymbol\Phi^{\top} = (\mathbf S^{\top}\mathbf K\mathbf S)^{-1}$ 精确成立，所以 T1 的弱形式损失是一个随 $\hat k$ 变化的对偶范数下的残差。

### 3.5 训练

`+beampinn/train.m`（设置取自 `params.json → iga_pinn`）：

- 参数从加扰的 Sobol 序列（Matoušek affine Owen）中抽取，每个 Adam 步 512 组。
- Adam 30000 步，学习率 $10^{-3}$，余弦衰减到 $10^{-5}$。
- 然后在固定的 4096 组参数上做 L-BFGS（`fminunc`，quasi-Newton，L-BFGS(50) Hessian 近似），至多 1000 次迭代。它的线搜索与 PyTorch 的 strong Wolfe 不同。
- 每 500 步在 50 个验证样本上计算 $w$ 相对 $L^2$ 误差的中位数，**保留最好的权重**。
- 单线程，双精度。输出：`results/runs_matlab/<name>/model.mat` 和 `history.json`。

运行：`pinnTrainAll('T1', {'energy','weak'}, 0:2)`（已有 `model.mat` 的运行会跳过）。

### 3.6 结果（test 集，200 个样本，3 个种子）

判据 **G2**（训练前写定）：$w$ 相对 $L^2$ 误差中位数 < 1e-3，最大值 < 1e-2。

| 损失 | $w$ 中位数 | $w$ p95 | $w$ 最大 | 能量范数中位数 | G2 |
|---|---|---|---|---|---|
| 能量形式 | 8.24e-4 / 7.74e-4 / 7.42e-4 | 2.04e-3 / 2.06e-3 / 1.95e-3 | 3.43e-3 / 3.00e-3 / 3.82e-3 | 1.80e-3 / 1.57e-3 / 1.52e-3 | 3/3 通过 |
| 弱形式 | 1.53e-3 / 1.44e-3 / 1.34e-3 | 5.29e-3 / 5.13e-3 / 5.05e-3 | 1.03e-2 / 8.46e-3 / 9.07e-3 | 2.86e-3 / 2.71e-3 / 2.50e-3 | 0/3 通过 |

- 外推集 $w$ 中位误差：能量形式 4.9e-3 – 7.0e-3，弱形式 1.2e-2 – 1.3e-2。
- 训练时间（单线程，三个进程并行）：能量形式 1250–1344 s，弱形式 1459–1488 s。一次全阶求解约 0.4 ms，所以在这个线性问题上 IGA-PINN 不省计算时间；它的价值在于损失不需要标签，并且给出完整的场。
- 能量形式的结果与之前的 PyTorch 实现一致（那里 $w$ 中位误差为 7.6e-4 – 8.4e-4）。
- 弱形式在所有种子上都没有通过 G2。原因还没有查；[method.zh.md 第 5.3 节](method.zh.md#53-两者的关系与条件数) 给出了一个关于条件数的假设。
- 全部指标：`results/runs_matlab/metrics.json`；训练好的权重：`results/runs_matlab/t1_{energy,weak}_s{0,1,2}/model.mat`。

评价一个已保存的模型：

```matlab
setupPaths;  b = beampinn.problem('T1');
q = load('../results/runs_matlab/t1_energy_s0/model.mat');
r = beampinn.evaluate(struct('b',b,'net',q.net,'p',q.p), 'test');   % 字段 w、th、M、V、energy_norm
```

## 4. T1 的 Deep Ritz（实验性）

代码：`+deepritz/`、`tests/test_deepritz.m`、`scripts/deepRitzTrainT1.m`、`scripts/deepRitzEvaluateT1.m`。目的是在同一个问题上，把离散能量 IGA-PINN 与真正的 Deep Ritz 方法做对比。

### 4.1 与离散能量 IGA-PINN 的关系

| | 离散能量 IGA-PINN | Deep Ritz |
|---|---|---|
| 试函数 | IGA 空间 $V_h$（$w$：$p=5$，$\theta$：$p=4$，40 个单元） | 网络 $u_\vartheta(\xi;\mu)$，不在 $V_h$ 内 |
| 网络 | $\mu\mapsto$ 86 个控制点系数 | $(\xi,\mu)\mapsto(w,\theta)$ |
| 损失 | $\Pi_h(\mathbf P)$ | 用 Gauss 积分计算的 $\Pi[u_\vartheta]$ |
| 本质边界条件 | 删去 3 个自由度 | 硬约束：乘以 $\xi(1-\xi)$、$\xi$ |
| 导数 | B 样条的解析导数 | 网络对 $\xi$ 求导 |

两者最小化同一个泛函 $\Pi$，区别只在试函数空间。把 Deep Ritz 的网络限制在 $V_h$ 内，即 $u_\vartheta = \sum_i P_i(\mu)N_i(\xi)$，就退化为离散能量 IGA-PINN。下面的检查 C1 从数值上验证了这一点。

### 4.2 方法

- 输入（5 维）：$\hat x = 2\xi-1$ 和第 3.1 节的 4 个归一化参数。网络 5 → 128 × 4（tanh）→ 2，输出 $(N_w,N_t)$。
- 硬约束与缩放：$w = s(\mu)\,\xi(1-\xi)\,N_w$，$\theta = s(\mu)\,\xi\,N_t$，振幅 $s(\mu)$ 与第 3.3 节相同。$w(0)=\theta(0)=w(1)=0$ 精确成立；$\theta(1)$ 不受约束（自然边界条件）。
- 导数：$w' = s[(1-2\xi)N_w + \xi(1-\xi)\,\partial_\xi N_w]$，$\theta' = s[N_t + \xi\,\partial_\xi N_t]$，$\partial_\xi = 2\partial_{\hat x}$。$\partial_\xi N$ 由 MLP 中的前向切向量传播得到：$h_l=\tanh(W_lh_{l-1}+b_l)$，$t_l = (1-h_l^2)\odot(W_l t_{l-1})$，$t_0 = \partial h_0/\partial\xi$；用 `dlarray` 写成，再调用一次 `dlgradient` 得到参数梯度（`+deepritz/field.m`、`+deepritz/loss.m`）。
- 积分：生产网格的 240 个 Gauss 点（`b.ops.xi_g`、`wq`），能分辨端部边界层。损失 $\frac1B\sum_b \Pi_b/s_b^2$（`+deepritz/energy.m`）。
- 变体 **DR-BL**：再加 4 个输入 $e^{-\xi/\ell_{s0}}$、$e^{-(1-\xi)/\ell_{s1}}$、$e^{-\xi/\ell_{b0}}$、$e^{-(1-\xi)/\ell_{b1}}$，其中 $\ell_s = \sqrt{\bar a/(\hat\phi\hat k)}$、$\ell_b = (e/\hat k)^{1/4}$ 取对应端点的值；它们对 $\xi$ 的导数也进入切向量。
- 训练同第 3.5 节，但出于计算量考虑，每个 Adam 步只用 64 组参数，L-BFGS 批量为 512；每 500 步验证，保留最好的权重。
- 评价（`+deepritz/evaluate.m`）：Gauss 点上的场误差；$e_{E2} = \lVert u_\vartheta-u^*\rVert_E/\lVert u^*\rVert_E$ 为主指标（因为 $u_\vartheta$ 不在 $V_h$ 内，$\Pi[u_\vartheta]$ 可能低于 $\Pi^*$），$e_{E1}$ 由能量差计算；用每单元 12 个而非 6 个 Gauss 点做积分检查。

### 4.3 现状

| 检查 | 结果 |
|---|---|
| C1：把全阶 IGA 解代入 Deep Ritz 的积分器，与 $\Pi_h$ 比较 | 完全相同（差为 0） |
| C2：硬约束 | 精确（0） |
| C3：对 $\xi$ 的导数与差分对照；参数梯度与差分对照 | ≤ 1.2e-9；≤ 7.9e-9 |
| C4：200 步冒烟训练 | 损失下降，无非有限值 |

**仓库中没有训练好的 Deep Ritz 模型。** 正式训练（DR 和 DR-BL 各 3 个种子）单线程每个 Adam 步 0.67 s（6 个运行并行时，每个约需 15 小时），在第 6000–6500 步时由我们主动停止。当时验证集上 $w$ 中位误差为 1.8e-2 – 3.0e-2（DR）和 3.3e-2 – 4.8e-2（DR-BL）；相近步数的离散能量 IGA-PINN 为 6.2e-3。由此还不能对最终精度下结论。

## 5. 本目录中其他 T1 代码

- `+collocpinn/`：基于强形式的配点 PINN（只做过冒烟测试，没有正式结果）。
- `scripts/runS1Matlab.m`：检查 G1，对单个 $\mu$ 不用网络直接优化 $\mathbf P$。单纯 L-BFGS 停在 1e-8 – 1e-6 的相对误差；加 Newton 或 trust-region 收尾后达到 1e-8。
- `scripts/pinnSmoke.m`：所有损失模式的短程冒烟训练。

## 6. 文件索引

| 作用 | 文件 |
|---|---|
| 截面和载荷 | `+timo/section.m`、`+beampinn/fields.m` |
| 网格分段、基函数矩阵 | `+iga/breaks.m`、`+iga/operators.m` |
| 由 `params.json` 读入生产网格 | `+beamio/prodOps.m` |
| 支座（$\mathbf S$） | `+timo/bc.m` |
| 全阶组装与求解 | `+timo/elemGrid.m`、`+timo/assembleElem.m`、`+timo/solve.m`、`+timo/solveSet.m` |
| QoI | `+timo/qoi.m`、`+timo/qoiNames.m` |
| 残差与能量（批量 / 逐单元） | `+beampinn/residualBatch.m`、`+beampinn/residualElem.m`、`+beampinn/residual.m` |
| $\mathbf K$ 乘向量 | `+beampinn/applyK.m` |
| 输出映射 | `+timo/precond_basis.m`、`+beampinn/param.m`、`+beampinn/amplitude.m`、`+beampinn/predict.m` |
| 损失、训练、评价 | `+beampinn/loss.m`、`+beampinn/train.m`、`+beampinn/evaluate.m`、`+beampinn/errors.m`、`+beampinn/energyNormError.m` |
| 数据生成 | `scripts/genDataset.m`、`scripts/genReference.m`、`scripts/exportOperators.m`、`scripts/genChecks.m` |
| 测试 | `tests/test_basis.m`、`tests/test_T0.m`、`tests/test_elem.m`、`tests/test_locking.m`、`tests/test_beampinn.m`、`tests/test_deepritz.m` |
