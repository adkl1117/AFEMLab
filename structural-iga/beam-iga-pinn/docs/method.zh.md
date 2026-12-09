# IGA-PINN：T1 与 T4 共用的方法

[English](method.md) · 算例细节：[T1 直梁](T1_straight_beam.zh.md) · [T4 扭转塔](T4_twisted_tower.zh.md)

（英文版为主版本，本文为中文翻译。）下文路径都相对于 `structural-iga/beam-iga-pinn/`。

## 1. 目标

两个算例都是线性的参数化等几何（IGA）问题：

$$
\mathbf K(\mu)\,\mathbf P = \mathbf F(\mu),
$$

其中 $\mathbf P$ 是位移场和转角场的 B 样条控制点系数，$\mu$ 是少量物理参数（T1 有 4 个，T4 有 3 个）。**IGA-PINN** 是一个神经网络 $\mathcal N_\vartheta$，训练目标是：对参数范围内的任意 $\mu$，

$$
\mathbf P_{\rm NN}(\mu) = \mathcal M\bigl(\mathcal N_\vartheta(\mathbf x(\mu));\mu\bigr) \approx \mathbf P^*(\mu) = \mathbf K(\mu)^{-1}\mathbf F(\mu).
$$

- $\mathbf x(\mu)$：归一化后的网络输入。
- $\mathcal N_\vartheta$：全连接 tanh 网络，权重为 $\vartheta$。
- $\mathcal M$：固定的输出映射（"白化"，见第 4 节），不参与训练。对给定的 $\mu$，它对网络输出是线性的，但系数可以随 $\mu$ 变化。

位移场始终是 $u(x;\mu) = \sum_i N_i(x)\,P_i(\mu)$，$N_i$ 是全阶模型的 B 样条基函数。网络只给出系数。

| 方法 | 网络输出 | 损失 | 是否需要标签 |
|---|---|---|---|
| 纯数据 MLP | $\mathbf P$ | $\lVert\mathbf P_{\rm NN}-\mathbf P^*\rVert^2$ | 需要 |
| 配点 PINN | 场 $u(x;\mu)$ | 强形式残差 + 边界罚项 | 不需要 |
| Deep Ritz | 场 $u(x;\mu)$ | 能量泛函 $\Pi[u]$，数值积分 | 不需要 |
| **IGA-PINN** | **IGA 控制点系数 $\mathbf P$** | **离散能量 $\Pi(\mathbf P)$ 或离散弱形式残差** | **损失中不需要**（验证、测试，以及 T1 中拟合输出振幅时用到全阶解） |

损失里的 $\mathbf K(\mu)$、$\mathbf F(\mu)$ 与全阶模型完全相同，所以对每个 $\mu$，损失的最优点就是全阶（Galerkin）解。因此网络误差是相对同一网格上的全阶解来衡量的，不包含离散误差。

## 2. 从能量泛函到离散残差

对势能为 $\Pi[u]$ 的线弹性结构：

1. **连续能量。** $\Pi[u] = \tfrac12 a(u,u) - \ell(u)$，$a$ 是对称的应变能双线性型，$\ell$ 是载荷泛函。
2. **一阶变分 = 弱形式（虚功原理）。** 对所有容许检验函数 $v$，$\delta\Pi = a(u,v) - \ell(v) = 0$。分部积分得到边界项；在自由端，它们给出自然边界条件（零弯矩、零剪力），所以这些条件从不需要显式施加。
3. **Galerkin 离散。** 试验函数与检验函数取同一组 B 样条，用 Gauss 积分，得到

$$
\Pi(\mathbf P;\mu) = \tfrac12\,\mathbf P^{\top}\mathbf K(\mu)\mathbf P - \mathbf F(\mu)^{\top}\mathbf P,
\qquad
\mathbf R(\mathbf P;\mu) = \frac{\partial\Pi}{\partial\mathbf P} = \mathbf K(\mu)\mathbf P - \mathbf F(\mu).
$$

（自由自由度上的）$\mathbf R = \mathbf 0$ 就是离散弱形式：第 $i$ 行是以基函数 $N_i$ 为检验函数的虚功方程。它同时也是 $\Pi$ 的驻值条件。

**本质边界条件。** 支座用嵌入（选择）矩阵 $\mathbf S$ 精确施加：$\mathbf P = \mathbf S\,\mathbf p_f$，$\mathbf S$ 的每一列对应一个自由控制点。开节点向量在端点插值，所以固定第一个或最后一个控制点就固定了端点值。平衡只要求在自由集上成立，$\mathbf S^{\top}\mathbf R = \mathbf 0$；在固定集上 $\mathbf R$ 就是支座反力。（T1 代码中 $\mathbf S$ 叫 `b.T`；本文中 $\mathbf T$ 专指 T4 的白化矩阵。）

**训练时从不形成 $\mathbf K$。** 一个训练批次最多有 512 组参数，每组的 $\mathbf K(\mu)$ 都不同。代码在 Gauss 点上计算应变和内力，再乘以转置的基函数矩阵，一次得到整批的 $\mathbf K(\mu)\mathbf P$（`+beampinn/residualBatch.m`、`+weakform/applyK.m`）。只有参考解、白化和检查才组装显式矩阵。

## 3. 网络

`+pinn/` 是两个算例共用的、与物理无关的小型网络底座：

| 文件 | 内容 |
|---|---|
| `+pinn/mlpInit.m` | 初始化；所有权重拼成一个列向量 `net.theta`；与 PyTorch `nn.Linear` 相同，权重和偏置在 $\pm1/\sqrt{n_{\rm in}}$ 内均匀分布，末层权重为小标准差 $\sigma$ 的 $\mathcal N(0,\sigma^2)$、偏置为零 |
| `+pinn/layer.m` | 从 `theta` 中取出第 $l$ 层的 $W_l$、$b_l$ |
| `+pinn/forward.m` | 前向计算，保存每一层的输入 `A{l}` |
| `+pinn/backward.m` | 手写反向传播：给定 $\partial\mathcal L/\partial\mathbf z$，返回 $\partial\mathcal L/\partial\vartheta$ |
| `+pinn/adamStep.m` | Adam（PyTorch 默认值：$\beta_1=0.9$，$\beta_2=0.999$，$\epsilon=10^{-8}$，无权重衰减） |

隐藏层用 $\tanh$，输出层是线性的。全部计算为双精度。

## 4. 输出映射（"白化"）

梯度下降最小化 $\Pi$ 的收敛速度由 Hessian 的条件数决定。如果网络直接输出 $\mathbf P$，Hessian 就是 $\mathbf K(\mu)$，条件数很大。做一次线性变量替换

$$
\mathbf P = s(\mu)\,\mathbf Q(\mu)\,\mathbf z, \qquad \mathbf A(\mu) := \mathbf Q^{\top}\mathbf K(\mu)\,\mathbf Q \approx \mathbf I,
$$

网络输出 $\mathbf z$ 就处在能量接近 $\tfrac12\lVert\mathbf z\rVert^2$ 的坐标中。标量振幅 $s(\mu)$ 把输出调到 $\mathcal O(1)$ 量级。

- **T4** 用固定的 Cholesky 因子：$\mathbf K(\mu_{\rm ref}) = \mathbf L\mathbf L^{\top}$，$\mathbf Q = \mathbf T = \mathbf L^{-\top}$，$s$ 为常数。
- **T1** 用考虑地基的基（方案 E），它精确跟随地基刚度 $\hat k$；振幅 $s(\mu)$ 随 $\hat k$ 变化。

细节见各算例文档。

## 5. 两种损失：能量形式与弱形式

两种损失用同一个残差 $\mathbf R = \mathbf K\mathbf P - \mathbf F$，只在 `loss.m` 的两个分支中不同。对单个样本（省略下标 $b$），$\mathbf P = s\mathbf Q\mathbf z$，定义

$$
\mathbf A = \mathbf Q^{\top}\mathbf K\mathbf Q,\qquad \mathbf r_w = \mathbf Q^{\top}\mathbf R = \mathbf Q^{\top}(\mathbf K\mathbf P - \mathbf F).
$$

$\mathbf r_w$ 是以 $\mathbf Q$ 的各列（而不是单个 B 样条）为检验函数的弱形式残差。代入 $\mathbf P = s\mathbf Q\mathbf z$ 得 $\mathbf r_w/s = \mathbf A\mathbf z - \mathbf Q^{\top}\mathbf F/s$。

### 5.1 能量形式（离散 Ritz 法）

$$
\frac{\Pi}{s^2} = \tfrac12\,\mathbf z^{\top}\mathbf A\mathbf z - \Bigl(\frac{\mathbf Q^{\top}\mathbf F}{s}\Bigr)^{\!\top}\mathbf z,
\qquad
\nabla_{\mathbf z}\frac{\Pi}{s^2} = \frac{\mathbf r_w}{s},
\qquad
\nabla^2_{\mathbf z}\frac{\Pi}{s^2} = \mathbf A .
$$

批量损失 $\mathcal L_E = \frac1B\sum_b \Pi_b/s_b^2$。除以 $s^2$ 使不同 $\mu$ 的能量量级一致。代码先算 $\partial\mathcal L_E/\partial\mathbf P = \mathbf R/(B s^2)$，再乘 $s\mathbf Q^{\top}$ 得到 $\partial\mathcal L_E/\partial\mathbf z$。

这就是限制在 IGA 空间内的 Ritz 法：对每个 $\mu$，网络选出使势能最小的系数。它等价于试函数空间取全阶模型 B 样条空间的参数化 Deep Ritz 方法（见 [T1 文档](T1_straight_beam.zh.md) 的 Deep Ritz 一节）。

### 5.2 弱形式（残差最小二乘）

$$
\frac{\lVert\mathbf r_w\rVert^2}{s^2} = \Bigl\lVert\mathbf A\mathbf z - \frac{\mathbf Q^{\top}\mathbf F}{s}\Bigr\rVert^2,
\qquad
\nabla_{\mathbf z} = \frac{2\,\mathbf A\,\mathbf r_w}{s},
\qquad
\nabla^2_{\mathbf z} = 2\mathbf A^2 .
$$

批量损失 $\mathcal L_W = \frac1B\sum_b\lVert\mathbf r_{w,b}\rVert^2/s_b^2$。代码中 $\partial\mathcal L_W/\partial\mathbf P = 2\mathbf K\mathbf Q\,\mathbf r_w/(B s^2)$ 需要多乘一次 $\mathbf K$，由 `applyK` 在不形成矩阵的情况下完成。

由于 $\mathbf Q\mathbf Q^{\top}\approx\mathbf K^{-1}$，这个损失近似等于 $\mathbf R^{\top}\mathbf K^{-1}\mathbf R = \lVert\mathbf P-\mathbf P^*\rVert_{\mathbf K}^2$，即能量范数误差的平方。它是对偶范数下的残差最小化，与用 Gram 矩阵加权残差的变分 PINN（VPINN）属于同一类。

### 5.3 两者的关系与条件数

两种损失的最优点相同（都是 Galerkin 解）。在输出坐标 $\mathbf z$ 中、固定 $\mu$ 时，能量形式的 Hessian 是 $\mathbf A$，弱形式是 $2\mathbf A^2$，所以 $\kappa(2\mathbf A^2) = \kappa(\mathbf A)^2$。白化使参考点附近 $\mathbf A\approx\mathbf I$；远离参考点时，弱形式把 $\mathbf A$ 对单位阵的偏离平方放大。这个分析只针对固定 $\mu$ 时的线性输出映射；在权重空间里训练的难度还取决于网络的 Jacobian。它与结果一致（T4 上两种形式接近，T1 上弱形式明显更差），但**还没有经过验证**。

### 5.4 对网络权重的梯度

两种损失都是 $\partial\mathcal L/\partial\vartheta = J_\vartheta^{\top}\,\partial\mathcal L/\partial\mathbf z$，$J_\vartheta$ 是网络输出对权重的 Jacobian，`pinn.backward` 逐层作用 $J_\vartheta^{\top}$。物理部分（$\partial\Pi/\partial\mathbf P=\mathbf R$）与网络部分因此分开，所以不需要自动微分。

实现细节：MATLAB 中每个样本占一行，所以 $\mathbf Q^{\top}\mathbf R$ 写作 `R*Q`。

## 6. 评价指标

- **能量范数误差**（主指标）：

$$
e_E = \frac{\lVert\mathbf P-\mathbf P^*\rVert_{\mathbf K}}{\lVert\mathbf P^*\rVert_{\mathbf K}},\qquad \lVert\mathbf v\rVert_{\mathbf K} = \sqrt{\mathbf v^{\top}\mathbf K(\mu)\mathbf v}.
$$

  T4 按定义计算（`+twistpinn/energyError.m`）。T1 用能量差计算，$e_E = \sqrt{(\Pi(\mathbf P)-\Pi^*)/(-\Pi^*)}$（`+beampinn/energyNormError.m`）。线性问题中两者相同，因为 $\Pi(\mathbf P)-\Pi^* = \tfrac12\lVert\mathbf P-\mathbf P^*\rVert_{\mathbf K}^2$，$-\Pi^* = \tfrac12\lVert\mathbf P^*\rVert_{\mathbf K}^2$。
- **场误差**（T1）：$w$、$\theta$、$M$、$V$ 在 Gauss 点上的相对 $L^2$ 误差。$V$ 取决于差值 $w'-\theta$，最敏感。
- **结果量（QoI）**：塔顶位移和应变能（T4）；最大挠度、端部弯矩、最大弯矩与剪力、地基反力、应变能（T1）。
- 在 test 集（200 个样本）上统计，3 个种子（0、1、2）分别报告。

## 7. 训练前的正确性检查

| 检查 | 内容 |
|---|---|
| 全阶解处的残差 | $\lVert\mathbf S^{\top}\mathbf R(\mathbf P^*)\rVert/\lVert\mathbf S^{\top}\mathbf F\rVert$ 在舍入误差量级 |
| 逐单元残差与批量残差 | 可读的单元循环（`residualElem.m`）与批量代码一致到 $10^{-11}$–$10^{-16}$ |
| 梯度与中心差分 | 手写的损失梯度在随机方向上与有限差分对照 |
| MATLAB 与 Python | 复现训练好的 Python 网络的损失、梯度和预测，相差 $\le 10^{-10}$（仓库含 T4 对照数据；T1 对照数据 24 MB，未放入仓库） |

全部检查用 `matlab/runAllTests.m` 运行。
