# T1: tapered Timoshenko beam on a Winkler foundation

[中文版](T1_straight_beam.zh.md) · Shared method: [method.md](method.md) · Other case: [T4 twisted tower](T4_twisted_tower.md)

Paths are relative to `structural-iga/beam-iga-pinn/`. Symbols and sign conventions: [`conventions.md`](../conventions.md). All parameters: [`params.json`](../params.json).

## 1. Problem

A non-dimensional planar Timoshenko beam (length $L=1$, coordinate $\xi\in[0,1]$) on a bilateral Winkler foundation.

| Item | Definition |
|---|---|
| Section factor | $\bar a(\xi) = 1-(1-r)\,\xi$ (linear taper, ratio $r$ of end to start height) |
| Bending stiffness | $e(\xi) = \bar a^3$ |
| Shear stiffness | $\bar a/\hat\phi$ |
| Foundation | bilateral (pulls and pushes), stiffness $\hat k$ |
| Load | $q(\xi) = 1 + a\,\xi$, positive downward (towards the foundation) |
| Supports | clamped at $\xi=0$ ($w=\theta=0$), pinned at $\xi=1$ ($w=0$) |

Sign convention: $w$ and $q$ are positive downward; $\gamma = w'-\theta$, so $\theta$ is the bending slope; output moment $M = -e\,\theta'$; shear force $V = (\bar a/\hat\phi)(w'-\theta)$.

**Parameters** $\mu = (r,\hat\phi,\hat k,a)$:

| Parameter | Range | Sampling |
|---|---|---|
| $r$ | [0.4, 1] | uniform |
| $\hat\phi$ (shear parameter) | [1e-3, 0.16] | log-uniform |
| $\hat k$ (foundation stiffness) | [10, 1e5] | log-uniform |
| $a$ (load slope) | [0, 1] | uniform |

**Main difficulty.** For a stiff foundation and a shear-soft beam, a thin shear boundary layer forms at both ends, of thickness about $\sqrt{\bar a/(\hat\phi\hat k)}$, down to about 0.008. A uniform mesh of 32 elements ($p=4$) gives a 22 % error in the maximum shear force at the corner $(\hat\phi,\hat k) = (0.16, 10^5)$.

## 2. Full-order model

### 2.1 Energy, weak form and natural boundary condition

**Step 1: energy functional.**

$$
\Pi[w,\theta;\mu] = \int_0^1\Bigl[\tfrac12\,e\,(\theta')^2 + \tfrac12\,\frac{\bar a}{\hat\phi}\,(w'-\theta)^2 + \tfrac12\,\hat k\,w^2 - q\,w\Bigr]\mathrm d\xi .
$$

The four terms are bending energy, shear energy, foundation energy and the work of the load. In the derivation write $M_e = e\,\theta'$ (the code variable `M` in `residualBatch.m`; the output moment is $-M_e$) and $V = \frac{\bar a}{\hat\phi}(w'-\theta)$.

**Step 2: first variation = weak form.** For all test functions $(v,\eta)$ with $v(0)=\eta(0)=v(1)=0$:

$$
\delta\Pi = \int_0^1\Bigl[e\,\theta'\,\eta' + \frac{\bar a}{\hat\phi}(w'-\theta)(v'-\eta) + \hat k\,w\,v - q\,v\Bigr]\mathrm d\xi = 0 .
$$

Integration by parts leaves the boundary term $[M_e\,\eta + V\,v]_0^1$. At $\xi=0$, $v=\eta=0$; at $\xi=1$, $v=0$ but $\eta$ is free, so $M_e(1)=0$: the **zero moment at the pinned end is a natural boundary condition** that the weak form imposes by itself.

**Step 3: B-spline discretisation.** $w=\sum_i N^w_i P^w_i$ (degree 5) and $\theta=\sum_j N^\theta_j P^\theta_j$ (degree 4) on the same knots ("mixed order": one degree lower for $\theta$, so that $w'-\theta$ can vanish exactly and the element does not lock in shear; `tests/test_locking.m`, `scripts/runLocking.m`). At Gauss point $g$:

$$
w_g = (\mathbf B_0\mathbf P^w)_g,\quad w'_g = (\mathbf B_1\mathbf P^w)_g,\quad \theta_g = (\mathbf C_0\mathbf P^\theta)_g,\quad \theta'_g = (\mathbf C_1\mathbf P^\theta)_g .
$$

`B0, B1, C0, C1` and the Gauss weights `wq` (called $W_g$ below) come from `+iga/operators.m`.

**Step 4: discrete energy.**

$$
\Pi(\mathbf P;\mu) = \sum_g W_g\Bigl[\tfrac12 M_{e,g}\,\theta'_g + \tfrac12 V_g\,(w'_g-\theta_g) + \tfrac12\hat k\,w_g^2 - q_g\,w_g\Bigr]
$$

```matlab
% +beampinn/residualBatch.m
V = f.a./f.phi.*(dw - th);  M = f.e.*dth;
Pi = (0.5*M.*dth + 0.5*V.*(dw - th) + 0.5*f.k.*wp.^2 - f.q.*w)*o.wq;
```

(`wp = w` in T1; the tensionless case T2 uses `max(w,0)`.)

**Step 5: discrete stationarity = discrete weak form.** Differentiating with respect to the control values, i.e. testing with every basis function,

$$
\frac{\partial\Pi}{\partial\mathbf P^w} = \sum_g W_g\bigl[V_g\,\mathbf B_{1,g} + (\hat k\,w_g - q_g)\,\mathbf B_{0,g}\bigr],\qquad
\frac{\partial\Pi}{\partial\mathbf P^\theta} = \sum_g W_g\bigl[M_{e,g}\,\mathbf C_{1,g} - V_g\,\mathbf C_{0,g}\bigr].
$$

Since $\Pi$ is quadratic in $\mathbf P$, this equals $\mathbf K(\mu)\mathbf P-\mathbf F(\mu)$ with

$$
\mathbf K = \sum_g W_g\Bigl[e_g\,\mathbf C_{1,g}^{\top}\mathbf C_{1,g} + \frac{\bar a_g}{\hat\phi}\,\mathbf b_g^{\top}\mathbf b_g + \hat k\,\mathbf B_{0,g}^{\top}\mathbf B_{0,g}\Bigr],\quad
\mathbf b_g = [\,\mathbf B_{1,g},\,-\mathbf C_{0,g}\,],\quad
\mathbf F = \sum_g W_g\,q_g\,[\,\mathbf B_{0,g},\,\mathbf 0\,]^{\top}
$$

(the first term acts on the $\theta$ block, the third on the $w$ block):

```matlab
% +beampinn/residualBatch.m
R = [(W.*V)*o.B1 + (W.*(f.k.*wp.*dp - f.q))*o.B0, (W.*M)*o.C1 - (W.*V)*o.C0];
```

`+beampinn/residualElem.m` computes the same residual element by element in textbook form (strain → stress resultant → tested with the local basis); `tests/test_beampinn.m` checks that both agree with the assembled `timo.assembleElem` matrices.

### 2.2 Mesh and supports

- **End-graded mesh** (`+iga/breaks.m`, `params.json → discretization.T1`): first element $h_0 = 2\times10^{-3}$ at each end, growing by 1.25 per element up to $\xi=0.2$, then 10 uniform elements in the middle; 40 elements in total, 6 Gauss points per element, **86 free control values**.
- **Supports** (`+timo/bc.m`): the embedding matrix $\mathbf S$ (code: `T`) removes $P^w_1$, $P^\theta_1$ (clamped at 0) and $P^w_n$ (pinned at 1). DOF layout: $\mathbf P = [\mathbf P^w;\mathbf P^\theta]$.
- **Assembly** (`+timo/elemGrid.m`, `+timo/assembleElem.m`) follows the loops of the group solver `tower/solveStraightTimoshenkoBeam.m`: element and Gauss-point loops, cane basis functions and knot refinement, local B-matrices, `K(loc,loc) += Ke*w`.

### 2.3 Verification of the full-order model

| Check | Content | Result | Code |
|---|---|---|---|
| T0 | cantilever / simply supported analytical solutions, locking test | pass | `scripts/runT0.m`, `scripts/runLocking.m`, `tests/test_T0.m`, `tests/test_locking.m` |
| cane baseline | same problem with cane's own Timoshenko element | agrees | `scripts/runCaneBaseline.m`, `+canebase/` |
| G-mesh-a | reference mesh (448 elements, $p=5$) bisected once more: all QoI change < 1e-9 | pass | `scripts/runT1Convergence.m` |
| G-mesh-b | reference vs `bvp5c` (RelTol 1e-10) at 3 points: < 1e-7 | pass (max 5.9e-9) | same |
| G-mesh-c | production mesh vs reference at 16 corners + centre: all QoI < 1e-4 | pass (max 2.2e-5) | same |

On the 200 test samples the production mesh differs from the reference mesh by at most 1.8e-5 in the QoI (`scripts/genReference.m`). The network errors below (median about 6e-4 to 5e-3) are one to two orders of magnitude larger, so the mesh does not limit the comparison.

Parameter sweeps around the centre point $(0.7, 0.01265, 100, 0.5)$ (`scripts/runT1Sweeps.m`) show that $\hat k$ has the largest effect on all QoI (the maximum shear force spans $10^{-2.0}$ to $10^{-0.14}$ on the $(\hat\phi,\hat k)$ map). This is why the output map of the network treats $\hat k$ separately (Section 3.3).

### 2.4 Data

`scripts/genDataset.m` (all files in `data/v3_elem/`, MAT v7, each with `meta` incl. the SHA-256 of `params.json`):

| File | Samples | Sampling (seed) | Use |
|---|---:|---|---|
| `ds_T1_train_N{20,50,100,200,500}_v2.mat` | 20–500 | LHS (0 + N) | baselines with labels; not used by the physics loss |
| `ds_T1_val_v2.mat` | 50 | LHS (1001) | model selection during training |
| `ds_T1_test_v2.mat` | 200 | LHS (2002) | final evaluation only |
| `ds_T1_extrap_v2.mat` | 50 | at least one parameter up to 15 % outside the box (3003) | extrapolation |
| `ds_T1_ampfit_v2.mat` | 50 | LHS (4004) | fitting the amplitude $s(\mu)$ only |
| `operators_T1_p5_grad40_ng6.mat`, `check_T1.mat` | | | basis matrices; S0 check data (`scripts/exportOperators.m`, `scripts/genChecks.m`) |

Each dataset holds `MU` ($N\times4$), the full control vectors `P` and the QoI. The reference solutions on the 448-element mesh (`ref_T1_*`, 10 MB) are not in the repository; regenerate them with `scripts/genReference.m`.

## 3. IGA-PINN for T1

Call chain:

```
scripts/pinnTrainAll.m
 └ beampinn.train                    Adam 30000 steps + L-BFGS (fminunc) up to 1000 iterations
    ├ beampinn.problem               production mesh (beamio.prodOps)
    ├ beampinn.param                 output map Q0, nu, kbar (scheme E)
    ├ beampinn.loss                  energy / weak / data / hybrid
    │  ├ beampinn.predict → normalize, amplitude, pinn.forward
    │  ├ beampinn.fields             section a, e and load q at the Gauss points
    │  ├ beampinn.residualBatch      R and Pi
    │  ├ beampinn.applyK             K times a vector (weak-form gradient)
    │  └ pinn.backward
    └ beampinn.errors                validation error, keep the best weights
beampinn.evaluate                    test / extrapolation sets
```

### 3.1 Input

`+beampinn/normalize.m`: $(r,\ \log_{10}\hat\phi,\ \log_{10}\hat k,\ a)\mapsto[-1,1]^4$ using the parameter box.

### 3.2 Network

4 → 128 → 128 → 128 → 128 → 86, tanh hidden layers, linear output; last layer initialised with $\mathcal N(0, 0.001^2)$ (`params.json → iga_pinn.net`).

### 3.3 Output map: foundation-aware basis (scheme E)

$\hat k$ spans four orders of magnitude, so one fixed whitening matrix is not enough. Split the stiffness on the free DOFs into a $\hat k$-independent part and the foundation part, at the reference point $\mu_{\rm ref} = (0.7, 0.01265, 100, 0.5)$:

$$
\mathbf K(\mu)\approx\bar{\mathbf K}_0 + \hat k\,\bar{\mathbf M},\qquad \bar{\mathbf K} = \bar{\mathbf K}_0 + \bar k\,\bar{\mathbf M},\quad \bar k = 100,
$$

with $\bar{\mathbf M} = \mathbf S^{\top}\,\mathrm{blkdiag}(\mathbf B_0^{\top}\mathrm{diag}(W)\mathbf B_0,\ \mathbf 0)\,\mathbf S$ (the foundation "mass" matrix). Solve the generalised eigenproblem (`+timo/precond_basis.m`):

$$
\bar{\mathbf K} = \mathbf R_c^{\top}\mathbf R_c,\quad \mathbf R_c^{-\top}\bar{\mathbf M}\mathbf R_c^{-1} = \mathbf U\,\mathrm{diag}(\nu)\,\mathbf U^{\top},\quad \boldsymbol\Phi = \mathbf R_c^{-1}\mathbf U
\ \Longrightarrow\ \boldsymbol\Phi^{\top}\bar{\mathbf K}\boldsymbol\Phi = \mathbf I,\ \ \boldsymbol\Phi^{\top}\bar{\mathbf M}\boldsymbol\Phi = \mathrm{diag}(\nu).
$$

Then

$$
\boldsymbol\Phi^{\top}\mathbf K(\hat k)\,\boldsymbol\Phi \approx \mathbf I + (\hat k-\bar k)\,\mathrm{diag}(\nu),
$$

and the diagonal scaling $\boldsymbol\Lambda(\mu) = \mathrm{diag}\bigl(1/\sqrt{1+(\hat k-\bar k)\nu_i}\bigr)$ (code: `c.D`) brings it back to about $\mathbf I$. **This is exact in the $\hat k$ direction** and approximate in $r$, $\hat\phi$, $a$. The output map is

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

The 5 coefficients $\mathbf c$ of the log-linear amplitude correction (`results/amp_fit_T1.json`) were fitted to **50 independent full-order solutions** (`ds_T1_ampfit`, seed 4004, not used for validation or testing). Strictly, T1 therefore uses 50 full-order solutions to set the output scale; the loss itself contains no labels. `+beampinn/param.m` also provides scheme A (eigenbasis of $\bar{\mathbf K}$) and the contact-aware schemes `Achi`/`Echi` used for T2.

### 3.4 Losses

Implemented in `+beampinn/loss.m` (see [method.md, Section 5](method.md#5-two-losses-energy-and-weak-form) for the derivation). With $\mathbf Q = \mathbf S\boldsymbol\Phi\boldsymbol\Lambda$:

| mode | loss per batch | gradient with respect to $\mathbf P$ |
|---|---|---|
| `'energy'` | $\frac1B\sum_b \Pi_b/s_b^2$ | $\mathbf R/(Bs^2)$ |
| `'weak'` | $\frac1B\sum_b \lVert\boldsymbol\Lambda\,\boldsymbol\Phi^{\top}\mathbf S^{\top}\mathbf R_b\rVert^2/s_b^2$ | $2\,\mathbf K\,\mathbf S\boldsymbol\Phi\boldsymbol\Lambda\,\mathbf r_w/(Bs^2)$ via `applyK` |
| `'data'` | mean squared error in whitened coordinates, on a labelled training set | (baseline only) |
| `'hybrid'` | energy + $\beta\cdot$ data | (not used for the results below) |

```matlab
% +beampinn/loss.m, weak branch
[R, chi] = beampinn.residualBatch(b, f, P);
r = ((R*b.T)*p.Q0).*c.D;                       % r_w = Lambda Phi' S' R (rows = samples)
val = mean(sum(r.^2,2)./s.^2);
dP = beampinn.applyK(b, f, chi, ((r.*c.D)*p.Q0')*b.T').*(2./(B*s.^2));
% both branches: chain rule P -> z, then back-propagation
grad = pinn.backward(m.net, c.A, (((dP*b.T).*s)*p.Q0).*c.D);
```

Since $\boldsymbol\Phi\boldsymbol\Lambda^2\boldsymbol\Phi^{\top} = (\mathbf S^{\top}\mathbf K\mathbf S)^{-1}$ exactly when only $\hat k$ differs from $\mu_{\rm ref}$, the weak loss of T1 is the residual in a dual norm that follows $\hat k$.

### 3.5 Training

`+beampinn/train.m` (settings from `params.json → iga_pinn`):

- Parameters drawn from a scrambled Sobol sequence (Matoušek affine Owen), 512 per Adam step.
- Adam, 30000 steps, learning rate $10^{-3}$ with cosine decay to $10^{-5}$.
- Then L-BFGS (`fminunc`, quasi-Newton with an L-BFGS(50) Hessian) on a fixed batch of 4096 parameter sets, up to 1000 iterations. Its line search differs from PyTorch's strong Wolfe search.
- Every 500 steps the median relative $L^2$ error of $w$ on the 50 validation samples is computed; **the best weights are kept**.
- Single thread, double precision. Output: `results/runs_matlab/<name>/model.mat` and `history.json`.

Run: `pinnTrainAll('T1', {'energy','weak'}, 0:2)` (skips runs that already have `model.mat`).

### 3.6 Results (test set, 200 samples; 3 seeds)

Acceptance criterion **G2**, fixed before training: median relative $L^2$ error of $w$ < 1e-3 and maximum < 1e-2.

| Loss | $w$ median | $w$ p95 | $w$ max | energy-norm median | G2 |
|---|---|---|---|---|---|
| energy | 8.24e-4 / 7.74e-4 / 7.42e-4 | 2.04e-3 / 2.06e-3 / 1.95e-3 | 3.43e-3 / 3.00e-3 / 3.82e-3 | 1.80e-3 / 1.57e-3 / 1.52e-3 | 3/3 pass |
| weak | 1.53e-3 / 1.44e-3 / 1.34e-3 | 5.29e-3 / 5.13e-3 / 5.05e-3 | 1.03e-2 / 8.46e-3 / 9.07e-3 | 2.86e-3 / 2.71e-3 / 2.50e-3 | 0/3 pass |

- Extrapolation set, $w$ median: energy 4.9e-3 – 7.0e-3, weak 1.2e-2 – 1.3e-2.
- Training time (single thread, three processes in parallel): energy 1250–1344 s, weak 1459–1488 s. One full-order solve takes about 0.4 ms, so on this linear problem the IGA-PINN does not save computing time; its value is a label-free loss and a full field output.
- The energy-form results match the earlier PyTorch implementation (median $w$ 7.6e-4 – 8.4e-4 there).
- The weak form fails G2 on all seeds. The cause has not been investigated; [method.md, Section 5.3](method.md#53-relation-and-a-conditioning-remark) gives a conditioning hypothesis.
- All numbers: `results/runs_matlab/metrics.json`; trained weights: `results/runs_matlab/t1_{energy,weak}_s{0,1,2}/model.mat`.

Evaluate a saved model:

```matlab
setupPaths;  b = beampinn.problem('T1');
q = load('../results/runs_matlab/t1_energy_s0/model.mat');
r = beampinn.evaluate(struct('b',b,'net',q.net,'p',q.p), 'test');   % fields w, th, M, V, energy_norm
```

## 4. Deep Ritz for T1 (experimental)

Code: `+deepritz/`, `tests/test_deepritz.m`, `scripts/deepRitzTrainT1.m`, `scripts/deepRitzEvaluateT1.m`. Written to compare the discrete-energy IGA-PINN with a genuine Deep Ritz method on the same problem.

### 4.1 Relation to the discrete energy IGA-PINN

| | discrete-energy IGA-PINN | Deep Ritz |
|---|---|---|
| Trial functions | IGA space $V_h$ ($w$: $p=5$, $\theta$: $p=4$, 40 elements) | network $u_\vartheta(\xi;\mu)$, not in $V_h$ |
| Network | $\mu\mapsto$ 86 control values | $(\xi,\mu)\mapsto(w,\theta)$ |
| Loss | $\Pi_h(\mathbf P)$ | $\Pi[u_\vartheta]$ by Gauss quadrature |
| Essential BC | remove 3 DOFs | hard constraint: multiply by $\xi(1-\xi)$, $\xi$ |
| Derivatives | analytic B-spline derivatives | network derivative in $\xi$ |

Both minimise the same functional $\Pi$; only the trial space differs. Restricting the Deep Ritz network to $V_h$, $u_\vartheta = \sum_i P_i(\mu)N_i(\xi)$, gives back the discrete-energy IGA-PINN. Check C1 below confirms this numerically.

### 4.2 Method

- Input (5): $\hat x = 2\xi-1$ and the 4 normalised parameters of Section 3.1. Network 5 → 128 × 4 (tanh) → 2, outputs $(N_w,N_t)$.
- Hard constraints and scaling: $w = s(\mu)\,\xi(1-\xi)\,N_w$, $\theta = s(\mu)\,\xi\,N_t$, with the same amplitude $s(\mu)$ as Section 3.3. $w(0)=\theta(0)=w(1)=0$ hold exactly; $\theta(1)$ is free (natural BC).
- Derivatives: $w' = s[(1-2\xi)N_w + \xi(1-\xi)\,\partial_\xi N_w]$, $\theta' = s[N_t + \xi\,\partial_\xi N_t]$, with $\partial_\xi = 2\partial_{\hat x}$. $\partial_\xi N$ is obtained by forward-mode tangent propagation through the MLP, $h_l=\tanh(W_lh_{l-1}+b_l)$, $t_l = (1-h_l^2)\odot(W_l t_{l-1})$, $t_0 = \partial h_0/\partial\xi$, written with `dlarray`; one `dlgradient` call then gives the parameter gradient (`+deepritz/field.m`, `+deepritz/loss.m`).
- Quadrature: the 240 Gauss points of the production mesh (`b.ops.xi_g`, `wq`), which resolve the end layers. Loss $\frac1B\sum_b \Pi_b/s_b^2$ (`+deepritz/energy.m`).
- Variant **DR-BL**: 4 extra inputs $e^{-\xi/\ell_{s0}}$, $e^{-(1-\xi)/\ell_{s1}}$, $e^{-\xi/\ell_{b0}}$, $e^{-(1-\xi)/\ell_{b1}}$ with $\ell_s = \sqrt{\bar a/(\hat\phi\hat k)}$, $\ell_b = (e/\hat k)^{1/4}$ at the respective end; their $\xi$-derivatives enter the tangent.
- Training as in Section 3.5 but 64 parameter sets per Adam step and an L-BFGS batch of 512 (cost); validation every 500 steps, best weights kept.
- Evaluation (`+deepritz/evaluate.m`): field errors at the Gauss points; $e_{E2} = \lVert u_\vartheta-u^*\rVert_E/\lVert u^*\rVert_E$ (main, because $\Pi[u_\vartheta]$ may fall below $\Pi^*$ outside $V_h$) and $e_{E1}$ from the energy difference; quadrature check with 12 instead of 6 Gauss points per element.

### 4.3 Status

| Check | Result |
|---|---|
| C1: $\Pi$ of the full-order IGA solution through the Deep Ritz integrator vs $\Pi_h$ | identical (difference 0) |
| C2: hard constraints | exact (0) |
| C3: $\xi$-derivatives vs differences; parameter gradient vs differences | ≤ 1.2e-9; ≤ 7.9e-9 |
| C4: 200-step smoke run | loss decreases, no non-finite values |

**No trained Deep Ritz model is included.** The formal runs (DR and DR-BL, 3 seeds each) cost 0.67 s per Adam step on one thread (about 15 h per run with 6 runs in parallel) and were stopped by us at step 6000–6500. At that point the validation median error of $w$ was 1.8e-2 – 3.0e-2 (DR) and 3.3e-2 – 4.8e-2 (DR-BL), against 6.2e-3 for the discrete-energy IGA-PINN at a similar step. No conclusion on the final accuracy can be drawn from this.

## 5. Other T1 code in this folder

- `+collocpinn/`: collocation PINN on the strong form (smoke runs only, no formal results).
- `scripts/runS1Matlab.m`: check G1, optimising $\mathbf P$ directly (no network) for single $\mu$. Plain L-BFGS stops at 1e-8 – 1e-6 relative error; with a Newton or trust-region finish it reaches 1e-8.
- `scripts/pinnSmoke.m`: short smoke runs of all loss modes.

## 6. File map

| Role | File |
|---|---|
| section and load | `+timo/section.m`, `+beampinn/fields.m` |
| mesh breaks, basis matrices | `+iga/breaks.m`, `+iga/operators.m` |
| production mesh from `params.json` | `+beamio/prodOps.m` |
| supports ($\mathbf S$) | `+timo/bc.m` |
| full-order assembly and solve | `+timo/elemGrid.m`, `+timo/assembleElem.m`, `+timo/solve.m`, `+timo/solveSet.m` |
| QoI | `+timo/qoi.m`, `+timo/qoiNames.m` |
| residual and energy (batched / element-wise) | `+beampinn/residualBatch.m`, `+beampinn/residualElem.m`, `+beampinn/residual.m` |
| $\mathbf K$ times a vector | `+beampinn/applyK.m` |
| output map | `+timo/precond_basis.m`, `+beampinn/param.m`, `+beampinn/amplitude.m`, `+beampinn/predict.m` |
| loss, training, evaluation | `+beampinn/loss.m`, `+beampinn/train.m`, `+beampinn/evaluate.m`, `+beampinn/errors.m`, `+beampinn/energyNormError.m` |
| data generation | `scripts/genDataset.m`, `scripts/genReference.m`, `scripts/exportOperators.m`, `scripts/genChecks.m` |
| tests | `tests/test_basis.m`, `tests/test_T0.m`, `tests/test_elem.m`, `tests/test_locking.m`, `tests/test_beampinn.m`, `tests/test_deepritz.m` |
