# T4: wind-loaded twisted tower (3D Timoshenko beam)

[中文版](T4_twisted_tower.zh.md) · Shared method: [method.md](method.md) · Other case: [T1 straight beam](T1_straight_beam.md)

Paths are relative to `structural-iga/beam-iga-pinn/`. The tower model is the group's code (`tower/`, version of 28 Nov 2026), used as it is; the IGA-PINN code is in `matlab/+weakform`, `matlab/+twistpinn` and `matlab/+twist`.

## 1. Problem

A tower of height $H = 180$ m with a solid elliptic cross-section, modelled as a 3D Timoshenko beam (SI units). The base is clamped, the top is free.

| Item | Value | Source |
|---|---|---|
| Height $H$ | 180 m | `tower/params.json → geometry.H` |
| Base ellipse, full axes | 35 m × 20 m (semi-axes $a=17.5$ m, $b=10$ m) | `geometry.a0`, `b0` |
| Twist | linear, $\psi(z) = \psi\,z/H$ ($\psi$: total twist of the top relative to the base) | group choice |
| Poisson ratio | $\nu = 0.3$ (equivalent value), $G = E/(2(1+\nu))$ | `structure.nu` |
| Young's modulus | equivalent $E$ such that an Euler–Bernoulli cantilever with this section has $f_1 = 0.2$ Hz at bulk density 200 kg/m³: $E = (2\pi f_1/1.8751^2)^2\,\rho A H^4/\min(I_{xx},I_{yy})$ | `tower/equivalentModulus.m` |
| Shear area | $A_s = k_s A$, $k_s = 6(1+\nu)/(7+6\nu)$ | `tower/ellipseSectionProperties.m` |

**Section stiffness.** For an ellipse with semi-axes $a$ (along the local major axis) and $b$:

$$
A=\pi ab,\quad I^0_{yy}=\tfrac{\pi}{4}a^3b,\quad I^0_{xx}=\tfrac{\pi}{4}ab^3,\quad J=\frac{\pi a^3b^3}{a^2+b^2}.
$$

The section at height $z$ is rotated by $\psi(z)$, so the bending stiffness matrix in global axes is

$$
\mathbf D(z) = E\begin{bmatrix} I_{yy}(z) & I_{xy}(z)\\ I_{xy}(z) & I_{xx}(z)\end{bmatrix},\quad
I_{yy} = I^0_{yy}\cos^2\psi + I^0_{xx}\sin^2\psi,\quad
I_{xx} = I^0_{yy}\sin^2\psi + I^0_{xx}\cos^2\psi,\quad
I_{xy} = (I^0_{yy}-I^0_{xx})\sin\psi\cos\psi .
$$

$I_{xy}\neq0$ couples bending in the $x$ and $y$ planes. In this model the twist enters **only** through $\mathbf D(z)$ (and through the wind load below); $A$, $A_s$, $J$ do not change with height.

**Wind load** (`tower/lineLoad.m`, vectorised in `+weakform/fields.m`): logarithmic profile with a Coriolis correction and strip theory,

$$
U(z) = U_{\rm ref}\,\frac{\ln(z_c/z_0) + 34.5 f z_c}{\ln(z_{\rm ref}/z_0) + 34.5 f z_{\rm ref}},\quad z_c=\max(z,z_{\min}),
\qquad
q(z) = \tfrac12\rho_{\rm air}\,U(z)^2\,D_{\rm w}(z)\,C_D,
$$

$$
D_{\rm w}(z) = 2\sqrt{a^2\sin^2\alpha + b^2\cos^2\alpha},\qquad \alpha = \theta - \psi(z),\qquad q_x = q\cos\theta,\ q_y = q\sin\theta .
$$

$D_{\rm w}$ is the width of the section projected normal to the wind (index w to distinguish it from $\mathbf D$). Constants: $\rho_{\rm air} = 1.225$ kg/m³, $f = 10^{-4}$ s⁻¹, $z_{\rm ref} = 80$ m, $z_{\min} = 5$ m, $C_D = 1$ (placeholder), $U_{\rm ref} = 40$ m/s fixed (results scale with $U_{\rm ref}^2$). $\theta$ is the direction the wind blows **towards** (the load direction), counter-clockwise from the base major axis.

**Parameters** $\mu = (\psi,\theta,z_0)$:

| Parameter | Range |
|---|---|
| $\psi$, total twist | [0°, 240°] |
| $\theta$, wind direction | [0°, 360°) |
| $z_0$, roughness length | [0.01, 0.10] m |

## 2. Full-order model

### 2.1 Energy and weak form

Displacements $\mathbf u = (u_x,u_y,u_z)$ and rotations $\boldsymbol\theta = (\theta_x,\theta_y,\varphi)$ along $z$. Strains:

$$
\kappa = \begin{bmatrix}\theta_y'\\ -\theta_x'\end{bmatrix},\qquad
\gamma = \begin{bmatrix}u_x'-\theta_y\\ u_y'+\theta_x\end{bmatrix},\qquad
\varepsilon = u_z',\qquad \text{twist rate } \varphi' .
$$

Potential energy:

$$
\Pi[\mathbf u,\boldsymbol\theta] = \int_0^H \tfrac12\Bigl[\kappa^{\top}\mathbf D\,\kappa + GA_s\,\gamma^{\top}\gamma + EA\,\varepsilon^2 + GJ\,(\varphi')^2\Bigr]\mathrm dz - \int_0^H\bigl(q_x u_x + q_y u_y\bigr)\mathrm dz .
$$

First variation (principle of virtual work): for all admissible $(\delta\mathbf u,\delta\boldsymbol\theta)$ vanishing at $z=0$,

$$
\int_0^H\Bigl[\delta\kappa^{\top}\mathbf D\,\kappa + GA_s\,\delta\gamma^{\top}\gamma + EA\,\delta\varepsilon\,\varepsilon + GJ\,\delta\varphi'\varphi'\Bigr]\mathrm dz = \int_0^H\bigl(q_x\,\delta u_x + q_y\,\delta u_y\bigr)\mathrm dz .
$$

The left side is the virtual work of the four stress resultants, the right side that of the wind. Zero moment, shear, axial force and torque at the free top are natural boundary conditions.

### 2.2 Discretisation (group defaults)

Bubnov–Galerkin with B-splines: displacements degree 3, rotations degree 2 (mixed order, no shear locking), 15 uniform elements, 4 Gauss points per element (`+weakform/discretize.m`, which follows the group solver: degree elevation of the straight line, then uniform knot refinement with cane). At each Gauss point the strain matrices of the 21 local DOFs (4 displacement control points × 3 + 3 rotation control points × 3) are stored:

| Matrix | Strain |
|---|---|
| `Bk` (2×21) | curvature $\kappa = [\theta_y';\,-\theta_x']$ |
| `Bg` (2×21) | shear strain $\gamma = [u_x'-\theta_y;\ u_y'+\theta_x]$ |
| `Ba` (1×21) | axial strain $\varepsilon = u_z'$ |
| `Bt` (1×21) | twist rate $\varphi'$ |

With $\mathbf p$ the local DOFs:

$$
\mathbf K(\mu) = \sum_g w_g\bigl[\mathbf B_k^{\top}\mathbf D_g\mathbf B_k + GA_s\mathbf B_g^{\top}\mathbf B_g + EA\,\mathbf B_a^{\top}\mathbf B_a + GJ\,\mathbf B_t^{\top}\mathbf B_t\bigr],\qquad
\mathbf F(\mu) = \sum_g w_g\,\mathbf N_g^{\top}\begin{bmatrix}q_x\\q_y\end{bmatrix}_g ,
$$

$$
\Pi(\mathbf P;\mu) = \tfrac12\mathbf P^{\top}\mathbf K(\mu)\mathbf P - \mathbf F(\mu)^{\top}\mathbf P,\qquad \mathbf R = \mathbf K(\mu)\mathbf P - \mathbf F(\mu).
$$

The element residual in readable form (`+weakform/residualElem.m`):

```matlab
m  = [s.D11(g) s.D12(g); s.D12(g) s.D22(g)]*(Bk*p);   % bending moments
v  = d.G*d.As*(Bg*p);                                 % shear forces
n  = d.E*d.A*(Ba*p);                                  % axial force
t  = d.G*d.J*(Bt*p);                                  % torque
r  = r + (Bk'*m + Bg'*v + Ba'*n + Bt'*t)*d.weight(g); % internal virtual work
r(iu) = r(iu) - d.NU(:,g)*s.qx(g)*d.weight(g);        % minus external virtual work
r(iv) = r(iv) - d.NU(:,g)*s.qy(g)*d.weight(g);
```

For training, the same operators are stored as global $(n_{\rm GP}\times n_{\rm DOF})$ matrices `K1, K2, G1, G2, AX, TO, UX, UY`; `+weakform/applyK.m` then computes $\mathbf K(\mu_b)\mathbf P_b$ for a whole batch without forming $\mathbf K$:

```matlab
k1 = P*d.K1';  k2 = P*d.K2';                                   % curvatures at all Gauss points
R = ((s.D11.*k1 + s.D12.*k2).*w)*d.K1 + ((s.D12.*k1 + s.D22.*k2).*w)*d.K2 ...
  + d.G*d.As*(((P*d.G1').*w)*d.G1 + ((P*d.G2').*w)*d.G2) ...
  + d.E*d.A*((P*d.AX').*w)*d.AX + d.G*d.J*((P*d.TO').*w)*d.TO;
```

**Degrees of freedom.** 18 displacement and 17 rotation control points, 105 DOFs:

1. 105 → 99: the 6 DOFs of the first control point (base, $z=0$) are fixed (clamped).
2. 99 → 66: the axial displacement $u_z$ and the twist $\varphi$ carry no load and, in this model, are not coupled to bending, so their solution is identically zero. The network outputs only the remaining 66 DOFs (`d.active`).

### 2.3 Verification of the full-order model

| Check | Result | Code |
|---|---|---|
| group regression checks | pass | `tower/verify_twist.m`, `tower/verify_uniformLoad.m` |
| $\mathbf K$, $\mathbf F$ of `+weakform` vs the group solver (20 parameter sets) | 1.6e-16 / 3.4e-16 | `scripts/T4pinnTest.m` |
| element-wise $\mathbf R$ vs $\mathbf K\mathbf P-\mathbf F$; batched vs element-wise | 2.4e-16; 1.9e-16 | same |
| residual of the full-order solution on the free DOFs | 1.3e-11 | same |
| Galerkin solution of `+weakform` vs the dataset | 4.1e-12 | same |
| every dataset sample vs the original group solver | ≤ 1e-12 | `scripts/T4generateData.m` |

The mesh is the group default. A convergence study of this mesh **under wind load** has not been done (the group compared with an analytical solution for a uniform load only, `tower/verify_uniformLoad.m`). The network errors below are measured against the full-order solution on the same mesh.

### 2.4 Data

`scripts/T4generateData.m`, `scripts/T4generateExtra.m` → `data/v3_elem/T4/` (independent randomised Latin hypercube samples, one seed per set):

| File | $N$ | Use |
|---|---:|---|
| `train_N{30,60,120,250,500}.mat` | 30–500 | data-only baselines (not used by the IGA-PINN) |
| `test_N200.mat` | 200 | evaluation |
| `operators.mat`, `operator_check.mat` | | $\mu$-independent basis data and its check (`+twist/exportOperators.m`, `scripts/T4checkOperators.m`) |

Each file holds `mu`, the control values `dU` (18×3) and `dR` (17×3) per sample in the group ordering (`+twistpinn/packP.m` converts them to the 105-vector), and the QoI (tip displacement components, magnitude, along-wind component, strain energy, base moments).

## 3. IGA-PINN for T4

Call chain:

```
scripts/T4pinnTrain.m
 └ twistpinn.train                   Adam 30000 steps
    ├ twist.context                  settings (pU = 3, 15 elements, U_ref = 40)
    ├ weakform.discretize            B matrices at the Gauss points
    ├ twistpinn.model                whitening T = L^{-T}, scale
    ├ twistpinn.sampleMu             a batch of parameters per step
    ├ twistpinn.loss                 energy / weak
    │  ├ twistpinn.predict → inputs, pinn.forward
    │  ├ weakform.fields             section stiffness + wind load
    │  ├ weakform.applyK, loadVector K*P and F
    │  └ pinn.backward
    └ twistpinn.energyError          validation error (recorded only)
scripts/T4pinnEvaluate.m             test set
```

### 3.1 Input

`+twistpinn/inputs.m`: $\bigl(\psi/120-1,\ \cos\theta,\ \sin\theta,\ (z_0-0.055)/0.045\bigr)$. The wind direction enters through $\cos\theta$, $\sin\theta$ so that 0° and 360° give the same input.

### 3.2 Network

4 → 96 → 96 → 96 → 66, tanh hidden layers, linear output; last layer initialised with $\mathcal N(0,0.005^2)$.

### 3.3 Output map: fixed Cholesky whitening

At $\mu_{\rm ref} = (120°, 45°, 0.04\ {\rm m})$, on the 66 active DOFs (`+twistpinn/model.m`):

$$
\mathbf K(\mu_{\rm ref}) = \mathbf L\mathbf L^{\top},\qquad \mathbf T = \mathbf L^{-\top},\qquad s = \lVert\mathbf T^{\top}\mathbf F(\mu_{\rm ref})\rVert,\qquad \mathbf P_{\rm active} = s\,\mathbf T\,\mathbf z .
$$

Then $\mathbf T^{\top}\mathbf K(\mu_{\rm ref})\mathbf T = \mathbf I$, and approximately so for $\mu$ near $\mu_{\rm ref}$. Unlike T1, the scale $s$ is a constant.

### 3.4 Losses

`+twistpinn/loss.m`:

```matlab
case 'weak'
    R = weakform.residualBatch(d, s, P);
    r = R(:,a)*m.T;                              % r_w = T' R_active: test functions = columns of T
    val = sum(r.^2,'all')/(B*m.scale^2);
    V = zeros(B, d.nDOF);  V(:,a) = r*m.T';
    dP = 2*weakform.applyK(d, s, V)/(B*m.scale^2);   % dL/dP = 2 K T T' R
case 'energy'
    KP = weakform.applyK(d, s, P);  F = weakform.loadVector(d, s);
    val = sum((0.5*KP - F).*P,'all')/(B*m.scale^2);  % mean Pi / scale^2
    dP = (KP - F)/(B*m.scale^2);                     % dPi/dP = R
...
grad = pinn.backward(m.net, A, dP(:,a)*m.T*m.scale); % chain rule P -> z, back-propagation
```

The weak loss is $\mathbf R^{\top}\mathbf K(\mu_{\rm ref})^{-1}\mathbf R$, the residual in the dual norm of the reference stiffness; for $\mu=\mu_{\rm ref}$ it equals the squared energy-norm error. See [method.md, Section 5](method.md#5-two-losses-energy-and-weak-form).

### 3.5 Training

`+twistpinn/train.m`:

- 128 parameter sets per step, drawn uniformly from the box (`+twistpinn/sampleMu.m`).
- Adam, 30000 steps, learning rate $10^{-3}$ with cosine decay to 5 % of it; no L-BFGS.
- 128 fixed validation points, energy-norm error recorded every 3000 steps; **recorded only, not used for selection**; the weights of the last step are kept.
- No labels anywhere in the loss.
- Single thread; 128–183 s per run. Output: `results/T4/matlab/<mode>_seed<k>.mat` (+ `.json` trace).

Run: `T4pinnTrain` (weak and energy, seeds 0–2) or `T4pinnTrain({'energy',0})`.

### 3.6 Results (`test_N200`, energy-norm error of the control values)

| Implementation and loss | seed 0 / 1 / 2 (mean error) | 3-seed mean | 3-seed mean of max error |
|---|---|---:|---:|
| MATLAB, energy | 0.301 % / 0.295 % / 0.286 % | 0.294 % | 1.20 % |
| MATLAB, weak | 0.333 % / 0.329 % / 0.330 % | 0.331 % | 1.29 % |
| PyTorch, energy (weights evaluated in MATLAB) | 0.296 % / 0.277 % / 0.285 % | 0.286 % | 1.10 % |
| PyTorch, weak (weights evaluated in MATLAB) | 0.324 % / 0.372 % / 0.338 % | 0.345 % | 1.23 % |

- The MATLAB and PyTorch implementations train from different random streams, so the weights are not identical; the accuracy agrees.
- On T4 the energy and weak forms are close (0.29 % vs 0.33 %), unlike T1.
- For comparison, data-only MLPs trained on $N$ full-order solutions (PyTorch, code not in this repository) reached a mean energy-norm error of 20.2 % / 8.8 % / 2.1 % for $N$ = 30 / 60 / 120 and 0.587 % / 0.261 % for $N$ = 250 / 500 (max 5.93 % / 2.89 %). By mean error the label-free IGA-PINN lies between 250 and 500 labels; by maximum error it is better than 500 labels.
- Cost: one full-order solve about 2.9 ms; training about 150 s. On this linear problem the IGA-PINN pays back only after roughly 6 × 10⁴ evaluations.
- All metrics: `results/T4/matlab/metrics.json`; `scripts/T4pinnEvaluate.m` recomputes them (it also evaluates the PyTorch weights stored in `results/T4/matlab/python_fixture.mat`).

## 4. File map

| Role | File |
|---|---|
| group tower model (unchanged) | `tower/ellipseSectionProperties.m`, `tower/equivalentModulus.m`, `tower/lineLoad.m`, `tower/solveStraightTimoshenkoBeam.m`, `tower/params.json` |
| project settings | `+twist/context.m` |
| $\mu$-independent operators, reference solve wrapper | `+twist/exportOperators.m`, `+twist/assembleOperators.m`, `+twist/solveReference.m`, `+twist/metadata.m` |
| discretisation | `+weakform/discretize.m` |
| section stiffness and wind load (batched) | `+weakform/fields.m` |
| $\mathbf K\mathbf P$, $\mathbf F$, $\mathbf R$ | `+weakform/applyK.m`, `+weakform/loadVector.m`, `+weakform/residualBatch.m` |
| readable residual, explicit $\mathbf K$, Galerkin solve | `+weakform/residualElem.m`, `+weakform/residual.m`, `+weakform/matrices.m`, `+weakform/solve.m` |
| network input, output map, prediction | `+twistpinn/inputs.m`, `+twistpinn/model.m`, `+twistpinn/predict.m`, `+twistpinn/packP.m` |
| loss, training, error | `+twistpinn/loss.m`, `+twistpinn/train.m`, `+twistpinn/sampleMu.m`, `+twistpinn/energyError.m` |
| data | `scripts/T4generateData.m`, `scripts/T4generateExtra.m`, `scripts/T4checkOperators.m` |
| checks and evaluation | `scripts/T4pinnTest.m`, `tests/test_twistpinn.m`, `scripts/T4pinnEvaluate.m` |
