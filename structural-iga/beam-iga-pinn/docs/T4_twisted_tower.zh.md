# T4：风载作用下的扭转塔（三维 Timoshenko 梁）

[English](T4_twisted_tower.md) · 共用方法：[method.zh.md](method.zh.md) · 另一个算例：[T1 直梁](T1_straight_beam.zh.md)

（英文版为主版本，本文为中文翻译。）路径相对于 `structural-iga/beam-iga-pinn/`。塔模型是组内代码（`tower/`，2026-11-28 版），原样使用；IGA-PINN 代码在 `matlab/+weakform`、`matlab/+twistpinn` 和 `matlab/+twist`。

## 1. 问题

高 $H = 180$ m、实心椭圆截面的塔，按三维 Timoshenko 梁建模（SI 单位）。底部固支，顶部自由。

| 项目 | 数值 | 来源 |
|---|---|---|
| 高度 $H$ | 180 m | `tower/params.json → geometry.H` |
| 底部椭圆全轴长 | 35 m × 20 m（半轴 $a=17.5$ m、$b=10$ m） | `geometry.a0`、`b0` |
| 扭转 | 线性，$\psi(z) = \psi\,z/H$（$\psi$：顶部相对底部的总扭转角） | 组内选择 |
| 泊松比 | $\nu = 0.3$（等效值），$G = E/(2(1+\nu))$ | `structure.nu` |
| 弹性模量 | 等效 $E$：使该截面的 Euler–Bernoulli 悬臂梁在等效密度 200 kg/m³ 下一阶频率 $f_1 = 0.2$ Hz，$E = (2\pi f_1/1.8751^2)^2\,\rho A H^4/\min(I_{xx},I_{yy})$ | `tower/equivalentModulus.m` |
| 剪切面积 | $A_s = k_s A$，$k_s = 6(1+\nu)/(7+6\nu)$ | `tower/ellipseSectionProperties.m` |

**截面刚度。** 半轴为 $a$（沿局部长轴）、$b$ 的椭圆：

$$
A=\pi ab,\quad I^0_{yy}=\tfrac{\pi}{4}a^3b,\quad I^0_{xx}=\tfrac{\pi}{4}ab^3,\quad J=\frac{\pi a^3b^3}{a^2+b^2}.
$$

高度 $z$ 处的截面转过 $\psi(z)$，所以整体坐标下的弯曲刚度矩阵为

$$
\mathbf D(z) = E\begin{bmatrix} I_{yy}(z) & I_{xy}(z)\\ I_{xy}(z) & I_{xx}(z)\end{bmatrix},\quad
I_{yy} = I^0_{yy}\cos^2\psi + I^0_{xx}\sin^2\psi,\quad
I_{xx} = I^0_{yy}\sin^2\psi + I^0_{xx}\cos^2\psi,\quad
I_{xy} = (I^0_{yy}-I^0_{xx})\sin\psi\cos\psi .
$$

$I_{xy}\neq0$ 使 $x$、$y$ 两个平面内的弯曲相互耦合。在这个模型里，扭转**只**通过 $\mathbf D(z)$（以及下面的风载）起作用；$A$、$A_s$、$J$ 不随高度变化。

**风载**（`tower/lineLoad.m`，批量版在 `+weakform/fields.m`）：带科氏修正的对数风剖面，加条带理论：

$$
U(z) = U_{\rm ref}\,\frac{\ln(z_c/z_0) + 34.5 f z_c}{\ln(z_{\rm ref}/z_0) + 34.5 f z_{\rm ref}},\quad z_c=\max(z,z_{\min}),
\qquad
q(z) = \tfrac12\rho_{\rm air}\,U(z)^2\,D_{\rm w}(z)\,C_D,
$$

$$
D_{\rm w}(z) = 2\sqrt{a^2\sin^2\alpha + b^2\cos^2\alpha},\qquad \alpha = \theta - \psi(z),\qquad q_x = q\cos\theta,\ q_y = q\sin\theta .
$$

$D_{\rm w}$ 是截面在垂直于风向上的投影宽度（下标 w 用来区别于刚度矩阵 $\mathbf D$）。常数：$\rho_{\rm air} = 1.225$ kg/m³，$f = 10^{-4}$ s⁻¹，$z_{\rm ref} = 80$ m，$z_{\min} = 5$ m，$C_D = 1$（占位值），$U_{\rm ref} = 40$ m/s 固定（结果按 $U_{\rm ref}^2$ 换算）。$\theta$ 是风**吹向**的方向（即载荷方向），从底部长轴起逆时针量取。

**参数** $\mu = (\psi,\theta,z_0)$：

| 参数 | 范围 |
|---|---|
| $\psi$，总扭转角 | [0°, 240°] |
| $\theta$，风向 | [0°, 360°) |
| $z_0$，地面粗糙度长度 | [0.01, 0.10] m |

## 2. 全阶模型

### 2.1 能量与弱形式

沿 $z$ 的位移 $\mathbf u = (u_x,u_y,u_z)$ 和转角 $\boldsymbol\theta = (\theta_x,\theta_y,\varphi)$。应变：

$$
\kappa = \begin{bmatrix}\theta_y'\\ -\theta_x'\end{bmatrix},\qquad
\gamma = \begin{bmatrix}u_x'-\theta_y\\ u_y'+\theta_x\end{bmatrix},\qquad
\varepsilon = u_z',\qquad \text{扭率 } \varphi' .
$$

势能：

$$
\Pi[\mathbf u,\boldsymbol\theta] = \int_0^H \tfrac12\Bigl[\kappa^{\top}\mathbf D\,\kappa + GA_s\,\gamma^{\top}\gamma + EA\,\varepsilon^2 + GJ\,(\varphi')^2\Bigr]\mathrm dz - \int_0^H\bigl(q_x u_x + q_y u_y\bigr)\mathrm dz .
$$

一阶变分（虚功原理）：对所有在 $z=0$ 处为零的容许 $(\delta\mathbf u,\delta\boldsymbol\theta)$，

$$
\int_0^H\Bigl[\delta\kappa^{\top}\mathbf D\,\kappa + GA_s\,\delta\gamma^{\top}\gamma + EA\,\delta\varepsilon\,\varepsilon + GJ\,\delta\varphi'\varphi'\Bigr]\mathrm dz = \int_0^H\bigl(q_x\,\delta u_x + q_y\,\delta u_y\bigr)\mathrm dz .
$$

左边是四种内力的虚功，右边是风载的虚功。自由顶端的零弯矩、零剪力、零轴力、零扭矩都是自然边界条件。

### 2.2 离散（组内默认设置）

用 B 样条做 Bubnov–Galerkin 离散：位移 3 次，转角 2 次（混合阶，无剪切锁定），15 个均匀单元，每单元 4 个 Gauss 点（`+weakform/discretize.m`，沿用组内求解器：先对直线升阶，再用 cane 均匀插入节点）。在每个 Gauss 点上，保存 21 个局部自由度（4 个位移控制点 × 3 + 3 个转角控制点 × 3）的应变矩阵：

| 矩阵 | 应变 |
|---|---|
| `Bk`（2×21） | 曲率 $\kappa = [\theta_y';\,-\theta_x']$ |
| `Bg`（2×21） | 剪应变 $\gamma = [u_x'-\theta_y;\ u_y'+\theta_x]$ |
| `Ba`（1×21） | 轴向应变 $\varepsilon = u_z'$ |
| `Bt`（1×21） | 扭率 $\varphi'$ |

记 $\mathbf p$ 为局部自由度：

$$
\mathbf K(\mu) = \sum_g w_g\bigl[\mathbf B_k^{\top}\mathbf D_g\mathbf B_k + GA_s\mathbf B_g^{\top}\mathbf B_g + EA\,\mathbf B_a^{\top}\mathbf B_a + GJ\,\mathbf B_t^{\top}\mathbf B_t\bigr],\qquad
\mathbf F(\mu) = \sum_g w_g\,\mathbf N_g^{\top}\begin{bmatrix}q_x\\q_y\end{bmatrix}_g ,
$$

$$
\Pi(\mathbf P;\mu) = \tfrac12\mathbf P^{\top}\mathbf K(\mu)\mathbf P - \mathbf F(\mu)^{\top}\mathbf P,\qquad \mathbf R = \mathbf K(\mu)\mathbf P - \mathbf F(\mu).
$$

单元残差的可读写法（`+weakform/residualElem.m`）：

```matlab
m  = [s.D11(g) s.D12(g); s.D12(g) s.D22(g)]*(Bk*p);   % 弯矩
v  = d.G*d.As*(Bg*p);                                 % 剪力
n  = d.E*d.A*(Ba*p);                                  % 轴力
t  = d.G*d.J*(Bt*p);                                  % 扭矩
r  = r + (Bk'*m + Bg'*v + Ba'*n + Bt'*t)*d.weight(g); % 内力虚功
r(iu) = r(iu) - d.NU(:,g)*s.qx(g)*d.weight(g);        % 减去外力虚功
r(iv) = r(iv) - d.NU(:,g)*s.qy(g)*d.weight(g);
```

训练时，同样的算子以全局矩阵（$n_{\rm GP}\times n_{\rm DOF}$）`K1, K2, G1, G2, AX, TO, UX, UY` 的形式保存；`+weakform/applyK.m` 不形成 $\mathbf K$，一次算出整批的 $\mathbf K(\mu_b)\mathbf P_b$：

```matlab
k1 = P*d.K1';  k2 = P*d.K2';                                   % 所有 Gauss 点上的曲率
R = ((s.D11.*k1 + s.D12.*k2).*w)*d.K1 + ((s.D12.*k1 + s.D22.*k2).*w)*d.K2 ...
  + d.G*d.As*(((P*d.G1').*w)*d.G1 + ((P*d.G2').*w)*d.G2) ...
  + d.E*d.A*((P*d.AX').*w)*d.AX + d.G*d.J*((P*d.TO').*w)*d.TO;
```

**自由度。** 18 个位移控制点和 17 个转角控制点，共 105 个自由度：

1. 105 → 99：固定第一个控制点（塔底 $z=0$）的 6 个自由度（固支）。
2. 99 → 66：轴向位移 $u_z$ 和扭转 $\varphi$ 不受载，在这个模型中也不与弯曲耦合，解恒为零。网络只输出其余 66 个自由度（`d.active`）。

### 2.3 全阶模型的验证

| 检查 | 结果 | 代码 |
|---|---|---|
| 组内回归检查 | 通过 | `tower/verify_twist.m`、`tower/verify_uniformLoad.m` |
| `+weakform` 的 $\mathbf K$、$\mathbf F$ 与组内求解器（20 组参数） | 1.6e-16 / 3.4e-16 | `scripts/T4pinnTest.m` |
| 逐单元 $\mathbf R$ 与 $\mathbf K\mathbf P-\mathbf F$；批量与逐单元 | 2.4e-16；1.9e-16 | 同上 |
| 全阶解在自由自由度上的残差 | 1.3e-11 | 同上 |
| `+weakform` 的 Galerkin 解与数据集 | 4.1e-12 | 同上 |
| 每个数据样本与原组内求解器 | ≤ 1e-12 | `scripts/T4generateData.m` |

网格是组内默认的。这套网格在**风载**下的收敛研究还没有做（组内只对均布载荷与解析解做过对比，`tower/verify_uniformLoad.m`）。下文的网络误差是相对同一网格上的全阶解来衡量的。

### 2.4 数据

由 `scripts/T4generateData.m`、`scripts/T4generateExtra.m` 生成，存放在 `data/v3_elem/T4/`（每组用独立的随机化拉丁超立方抽样，各有一个种子）：

| 文件 | $N$ | 用途 |
|---|---:|---|
| `train_N{30,60,120,250,500}.mat` | 30–500 | 纯数据基线（IGA-PINN 不用） |
| `test_N200.mat` | 200 | 评价 |
| `operators.mat`、`operator_check.mat` | | 与 $\mu$ 无关的基函数数据及其检查（`+twist/exportOperators.m`、`scripts/T4checkOperators.m`） |

每个文件含 `mu`、每个样本按组内顺序排列的控制点 `dU`（18×3）和 `dR`（17×3）（`+twistpinn/packP.m` 把它们转成 105 维向量），以及 QoI（塔顶位移分量、大小、沿风向分量、应变能、底部弯矩）。

## 3. T4 的 IGA-PINN

调用链：

```
scripts/T4pinnTrain.m
 └ twistpinn.train                   Adam 30000 步
    ├ twist.context                  设置（pU = 3、15 个单元、U_ref = 40）
    ├ weakform.discretize            Gauss 点上的 B 矩阵
    ├ twistpinn.model                白化 T = L^{-T}、scale
    ├ twistpinn.sampleMu             每步抽一批参数
    ├ twistpinn.loss                 energy / weak
    │  ├ twistpinn.predict → inputs, pinn.forward
    │  ├ weakform.fields             截面刚度 + 风载
    │  ├ weakform.applyK, loadVector K*P 与 F
    │  └ pinn.backward
    └ twistpinn.energyError          验证误差（只记录）
scripts/T4pinnEvaluate.m             test 集
```

### 3.1 输入

`+twistpinn/inputs.m`：$\bigl(\psi/120-1,\ \cos\theta,\ \sin\theta,\ (z_0-0.055)/0.045\bigr)$。风向通过 $\cos\theta$、$\sin\theta$ 输入，保证 0° 和 360° 的输入相同。

### 3.2 网络

4 → 96 → 96 → 96 → 66，隐藏层 tanh，输出线性；末层用 $\mathcal N(0,0.005^2)$ 初始化。

### 3.3 输出映射：固定的 Cholesky 白化

在 $\mu_{\rm ref} = (120°, 45°, 0.04\ {\rm m})$，对 66 个 active 自由度（`+twistpinn/model.m`）：

$$
\mathbf K(\mu_{\rm ref}) = \mathbf L\mathbf L^{\top},\qquad \mathbf T = \mathbf L^{-\top},\qquad s = \lVert\mathbf T^{\top}\mathbf F(\mu_{\rm ref})\rVert,\qquad \mathbf P_{\rm active} = s\,\mathbf T\,\mathbf z .
$$

于是 $\mathbf T^{\top}\mathbf K(\mu_{\rm ref})\mathbf T = \mathbf I$，$\mu$ 靠近 $\mu_{\rm ref}$ 时近似成立。与 T1 不同，这里的缩放 $s$ 是常数。

### 3.4 损失

`+twistpinn/loss.m`：

```matlab
case 'weak'
    R = weakform.residualBatch(d, s, P);
    r = R(:,a)*m.T;                              % r_w = T' R_active：检验函数取 T 的各列
    val = sum(r.^2,'all')/(B*m.scale^2);
    V = zeros(B, d.nDOF);  V(:,a) = r*m.T';
    dP = 2*weakform.applyK(d, s, V)/(B*m.scale^2);   % dL/dP = 2 K T T' R
case 'energy'
    KP = weakform.applyK(d, s, P);  F = weakform.loadVector(d, s);
    val = sum((0.5*KP - F).*P,'all')/(B*m.scale^2);  % mean Pi / scale^2
    dP = (KP - F)/(B*m.scale^2);                     % dPi/dP = R
...
grad = pinn.backward(m.net, A, dP(:,a)*m.T*m.scale); % 链式法则 P -> z，反传
```

弱形式损失为 $\mathbf R^{\top}\mathbf K(\mu_{\rm ref})^{-1}\mathbf R$，即参考刚度对偶范数下的残差；当 $\mu=\mu_{\rm ref}$ 时它等于能量范数误差的平方。见 [method.zh.md 第 5 节](method.zh.md#5-两种损失能量形式与弱形式)。

### 3.5 训练

`+twistpinn/train.m`：

- 每步从参数范围内均匀抽取 128 组参数（`+twistpinn/sampleMu.m`）。
- Adam 30000 步，学习率 $10^{-3}$，余弦衰减到它的 5%；不用 L-BFGS。
- 128 个固定验证点，每 3000 步记录一次能量范数误差；**只记录、不用于选模型**，保留最后一步的权重。
- 损失中完全不用标签。
- 单线程，每次 128–183 s。输出：`results/T4/matlab/<mode>_seed<k>.mat`（另有 `.json` 训练记录）。

运行：`T4pinnTrain`（weak 和 energy，种子 0–2）或 `T4pinnTrain({'energy',0})`。

### 3.6 结果（`test_N200`，控制点的能量范数误差）

| 实现与损失 | 种子 0 / 1 / 2（平均误差） | 3 种子平均 | 3 种子最大误差的平均 |
|---|---|---:|---:|
| MATLAB，能量形式 | 0.301% / 0.295% / 0.286% | 0.294% | 1.20% |
| MATLAB，弱形式 | 0.333% / 0.329% / 0.330% | 0.331% | 1.29% |
| PyTorch，能量形式（权重在 MATLAB 中评价） | 0.296% / 0.277% / 0.285% | 0.286% | 1.10% |
| PyTorch，弱形式（权重在 MATLAB 中评价） | 0.324% / 0.372% / 0.338% | 0.345% | 1.23% |

- MATLAB 和 PyTorch 的随机数流不同，所以权重不会逐位一致；精度一致。
- 在 T4 上能量形式和弱形式接近（0.29% 对 0.33%），这一点与 T1 不同。
- 作为对比，用 $N$ 个全阶解训练的纯数据 MLP（PyTorch，代码不在本仓库）在 $N$ = 30 / 60 / 120 时平均能量范数误差为 20.2% / 8.8% / 2.1%，$N$ = 250 / 500 时为 0.587% / 0.261%（最大误差 5.93% / 2.89%）。按平均误差，无标签的 IGA-PINN 介于 250 和 500 个标签之间；按最大误差，它好于 500 个标签。
- 成本：一次全阶求解约 2.9 ms，训练约 150 s。在这个线性问题上，IGA-PINN 大约要调用 6 × 10⁴ 次才能回本。
- 全部指标：`results/T4/matlab/metrics.json`；`scripts/T4pinnEvaluate.m` 会重新计算它们（同时评价 `results/T4/matlab/python_fixture.mat` 中保存的 PyTorch 权重）。

## 4. 文件索引

| 作用 | 文件 |
|---|---|
| 组内塔模型（未改动） | `tower/ellipseSectionProperties.m`、`tower/equivalentModulus.m`、`tower/lineLoad.m`、`tower/solveStraightTimoshenkoBeam.m`、`tower/params.json` |
| 项目设置 | `+twist/context.m` |
| 与 $\mu$ 无关的算子、参考解封装 | `+twist/exportOperators.m`、`+twist/assembleOperators.m`、`+twist/solveReference.m`、`+twist/metadata.m` |
| 离散 | `+weakform/discretize.m` |
| 截面刚度与风载（批量） | `+weakform/fields.m` |
| $\mathbf K\mathbf P$、$\mathbf F$、$\mathbf R$ | `+weakform/applyK.m`、`+weakform/loadVector.m`、`+weakform/residualBatch.m` |
| 可读残差、显式 $\mathbf K$、Galerkin 求解 | `+weakform/residualElem.m`、`+weakform/residual.m`、`+weakform/matrices.m`、`+weakform/solve.m` |
| 网络输入、输出映射、预测 | `+twistpinn/inputs.m`、`+twistpinn/model.m`、`+twistpinn/predict.m`、`+twistpinn/packP.m` |
| 损失、训练、误差 | `+twistpinn/loss.m`、`+twistpinn/train.m`、`+twistpinn/sampleMu.m`、`+twistpinn/energyError.m` |
| 数据 | `scripts/T4generateData.m`、`scripts/T4generateExtra.m`、`scripts/T4checkOperators.m` |
| 检查与评价 | `scripts/T4pinnTest.m`、`tests/test_twistpinn.m`、`scripts/T4pinnEvaluate.m` |
