# IGA-PINN: method shared by T1 and T4

[中文版](method.zh.md) · Case details: [T1 straight beam](T1_straight_beam.md) · [T4 twisted tower](T4_twisted_tower.md)

All paths below are relative to `structural-iga/beam-iga-pinn/`.

## 1. Goal

Both cases are linear, parametrised isogeometric (IGA) problems

$$
\mathbf K(\mu)\,\mathbf P = \mathbf F(\mu),
$$

where $\mathbf P$ holds the B-spline control values of the displacement and rotation fields and $\mu$ is a small vector of physical parameters (4 for T1, 3 for T4). An **IGA-PINN** is a neural network $\mathcal N_\vartheta$ trained so that, for any $\mu$ in the parameter box,

$$
\mathbf P_{\rm NN}(\mu) = \mathcal M\bigl(\mathcal N_\vartheta(\mathbf x(\mu));\mu\bigr) \approx \mathbf P^*(\mu) = \mathbf K(\mu)^{-1}\mathbf F(\mu).
$$

- $\mathbf x(\mu)$: normalised network input.
- $\mathcal N_\vartheta$: fully connected tanh network with weights $\vartheta$.
- $\mathcal M$: a fixed output map ("whitening", Section 4). It is not trained. For a given $\mu$ it is linear in the network output, but its coefficients may depend on $\mu$.

The displacement field is always $u(x;\mu) = \sum_i N_i(x)\,P_i(\mu)$ with the B-spline basis $N_i$ of the full-order model. The network only predicts coefficients.

| Method | Network output | Loss | Labels needed |
|---|---|---|---|
| Data-only MLP | $\mathbf P$ | $\lVert\mathbf P_{\rm NN}-\mathbf P^*\rVert^2$ | yes |
| Collocation PINN | field $u(x;\mu)$ | strong-form residual + boundary penalty | no |
| Deep Ritz | field $u(x;\mu)$ | energy functional $\Pi[u]$, quadrature | no |
| **IGA-PINN** | **IGA control values $\mathbf P$** | **discrete energy $\Pi(\mathbf P)$ or discrete weak-form residual** | **not in the loss** (full-order solutions are used for validation, testing and, in T1, for fitting an output amplitude) |

Because $\mathbf K(\mu)$ and $\mathbf F(\mu)$ in the loss are exactly those of the full-order model, the minimiser of the loss for each $\mu$ is the full-order (Galerkin) solution. The network error is therefore measured against the full-order solution on the same mesh; it does not include discretisation error.

## 2. From the energy functional to the discrete residual

For a linear elastic structure with potential energy $\Pi[u]$:

1. **Continuous energy.** $\Pi[u] = \tfrac12 a(u,u) - \ell(u)$, with the symmetric bilinear strain-energy form $a$ and the load functional $\ell$.
2. **First variation = weak form (principle of virtual work).** $\delta\Pi = a(u,v) - \ell(v) = 0$ for all admissible test functions $v$. Integrating by parts yields the boundary terms; at free ends they give the natural boundary conditions (zero moment, zero shear), so these are never imposed explicitly.
3. **Galerkin discretisation.** Trial and test functions are the same B-splines. With Gauss quadrature this gives

$$
\Pi(\mathbf P;\mu) = \tfrac12\,\mathbf P^{\top}\mathbf K(\mu)\mathbf P - \mathbf F(\mu)^{\top}\mathbf P,
\qquad
\mathbf R(\mathbf P;\mu) = \frac{\partial\Pi}{\partial\mathbf P} = \mathbf K(\mu)\mathbf P - \mathbf F(\mu).
$$

$\mathbf R = \mathbf 0$ (on the free degrees of freedom) is the discrete weak form: row $i$ is the virtual-work equation tested with basis function $N_i$. It is also the stationarity condition of $\Pi$.

**Essential boundary conditions.** Supports are imposed exactly by an embedding (selection) matrix $\mathbf S$: $\mathbf P = \mathbf S\,\mathbf p_f$, where the columns of $\mathbf S$ are the free control values. Open knot vectors interpolate the end values, so fixing the first/last control value fixes the end value. Equilibrium holds on the free set, $\mathbf S^{\top}\mathbf R = \mathbf 0$; on the fixed set $\mathbf R$ holds the support reactions. (In the T1 code $\mathbf S$ is called `b.T`; in this text $\mathbf T$ is reserved for the T4 whitening matrix.)

**$\mathbf K$ is never formed during training.** A training batch contains up to 512 parameter sets, each with its own $\mathbf K(\mu)$. The code evaluates strains and stress resultants at the Gauss points and multiplies by the transposed basis matrices, which is $\mathbf K(\mu)\mathbf P$ for the whole batch at once (`+beampinn/residualBatch.m`, `+weakform/applyK.m`). Explicit matrices are assembled only for reference solutions, whitening and checks.

## 3. Network

`+pinn/` is a small, physics-free network core shared by both cases:

| File | Content |
|---|---|
| `+pinn/mlpInit.m` | initialisation; all weights packed into one column vector `net.theta` ; weights and biases uniform in $\pm1/\sqrt{n_{\rm in}}$ as in PyTorch `nn.Linear`, last-layer weights $\mathcal N(0,\sigma^2)$ with small $\sigma$ and zero bias |
| `+pinn/layer.m` | views $W_l$, $b_l$ of layer $l$ inside `theta` |
| `+pinn/forward.m` | forward pass, keeps the input `A{l}` of every layer |
| `+pinn/backward.m` | hand-written back-propagation: given $\partial\mathcal L/\partial\mathbf z$, returns $\partial\mathcal L/\partial\vartheta$ |
| `+pinn/adamStep.m` | Adam (defaults of PyTorch: $\beta_1=0.9$, $\beta_2=0.999$, $\epsilon=10^{-8}$, no weight decay) |

Hidden layers use $\tanh$; the output layer is linear. All computations are in double precision.

## 4. Output map ("whitening")

Gradient descent on $\Pi$ converges at a rate set by the condition number of the Hessian. If the network output were $\mathbf P$ itself, the Hessian would be $\mathbf K(\mu)$, whose condition number is large. A linear change of variables

$$
\mathbf P = s(\mu)\,\mathbf Q(\mu)\,\mathbf z, \qquad \mathbf A(\mu) := \mathbf Q^{\top}\mathbf K(\mu)\,\mathbf Q \approx \mathbf I,
$$

lets the network output $\mathbf z$ live in coordinates where the energy is close to $\tfrac12\lVert\mathbf z\rVert^2$. The scalar amplitude $s(\mu)$ brings the outputs to $\mathcal O(1)$.

- **T4** uses a fixed Cholesky factor: $\mathbf K(\mu_{\rm ref}) = \mathbf L\mathbf L^{\top}$, $\mathbf Q = \mathbf T = \mathbf L^{-\top}$, and a constant $s$.
- **T1** uses a foundation-aware basis that follows the foundation stiffness $\hat k$ exactly (scheme E), and an amplitude $s(\mu)$ that depends on $\hat k$.

Details are in the case documents.

## 5. Two losses: energy and weak form

Both losses use the same residual $\mathbf R = \mathbf K\mathbf P - \mathbf F$; they differ only in two branches of `loss.m`. For one sample (index $b$ dropped), with $\mathbf P = s\mathbf Q\mathbf z$, define

$$
\mathbf A = \mathbf Q^{\top}\mathbf K\mathbf Q,\qquad \mathbf r_w = \mathbf Q^{\top}\mathbf R = \mathbf Q^{\top}(\mathbf K\mathbf P - \mathbf F).
$$

$\mathbf r_w$ is the weak-form residual tested with the columns of $\mathbf Q$ instead of the individual B-splines. Substituting $\mathbf P = s\mathbf Q\mathbf z$ gives $\mathbf r_w/s = \mathbf A\mathbf z - \mathbf Q^{\top}\mathbf F/s$.

### 5.1 Energy form (discrete Ritz)

$$
\frac{\Pi}{s^2} = \tfrac12\,\mathbf z^{\top}\mathbf A\mathbf z - \Bigl(\frac{\mathbf Q^{\top}\mathbf F}{s}\Bigr)^{\!\top}\mathbf z,
\qquad
\nabla_{\mathbf z}\frac{\Pi}{s^2} = \frac{\mathbf r_w}{s},
\qquad
\nabla^2_{\mathbf z}\frac{\Pi}{s^2} = \mathbf A .
$$

Batch loss $\mathcal L_E = \frac1B\sum_b \Pi_b/s_b^2$. Dividing by $s^2$ makes the energies of different $\mu$ comparable. In the code, $\partial\mathcal L_E/\partial\mathbf P = \mathbf R/(B s^2)$ is computed first and then multiplied by $s\mathbf Q^{\top}$ to obtain $\partial\mathcal L_E/\partial\mathbf z$.

This is the Ritz method restricted to the IGA space: the network chooses, for each $\mu$, the coefficients that minimise the potential energy. It is equivalent to a parametrised Deep Ritz method whose trial space is the B-spline space of the full-order model (see the Deep Ritz section of the [T1 document](T1_straight_beam.md)).

### 5.2 Weak form (residual least squares)

$$
\frac{\lVert\mathbf r_w\rVert^2}{s^2} = \Bigl\lVert\mathbf A\mathbf z - \frac{\mathbf Q^{\top}\mathbf F}{s}\Bigr\rVert^2,
\qquad
\nabla_{\mathbf z} = \frac{2\,\mathbf A\,\mathbf r_w}{s},
\qquad
\nabla^2_{\mathbf z} = 2\mathbf A^2 .
$$

Batch loss $\mathcal L_W = \frac1B\sum_b\lVert\mathbf r_{w,b}\rVert^2/s_b^2$. In the code, $\partial\mathcal L_W/\partial\mathbf P = 2\mathbf K\mathbf Q\,\mathbf r_w/(B s^2)$ needs one more product with $\mathbf K$, done matrix-free by `applyK`.

Since $\mathbf Q\mathbf Q^{\top}\approx\mathbf K^{-1}$, the loss is approximately $\mathbf R^{\top}\mathbf K^{-1}\mathbf R = \lVert\mathbf P-\mathbf P^*\rVert_{\mathbf K}^2$, the squared energy-norm error. It is a residual minimisation in a dual norm, related to variational PINNs (VPINN) with a Gram-matrix-weighted residual.

### 5.3 Relation and a conditioning remark

Both losses have the same minimiser (the Galerkin solution). In output coordinates $\mathbf z$ and for fixed $\mu$, the Hessian is $\mathbf A$ for the energy form and $2\mathbf A^2$ for the weak form, so $\kappa(2\mathbf A^2) = \kappa(\mathbf A)^2$. Whitening makes $\mathbf A\approx\mathbf I$ near the reference point; away from it the weak form squares the deviation. This analysis covers only the linear output map at fixed $\mu$; the training difficulty in weight space also depends on the network Jacobian. It is consistent with the results (the two forms are close on T4 and the weak form is clearly worse on T1), but it is **an unverified explanation**.

### 5.4 Gradient to the weights

For both losses, $\partial\mathcal L/\partial\vartheta = J_\vartheta^{\top}\,\partial\mathcal L/\partial\mathbf z$, where $J_\vartheta$ is the Jacobian of the network output with respect to the weights; `pinn.backward` applies $J_\vartheta^{\top}$ layer by layer. The physics part ($\partial\Pi/\partial\mathbf P=\mathbf R$) and the network part are therefore separated, which is why no automatic differentiation is needed.

Implementation note: in MATLAB each sample is a row, so $\mathbf Q^{\top}\mathbf R$ is written `R*Q`.

## 6. Evaluation metrics

- **Energy-norm error** (main metric):

$$
e_E = \frac{\lVert\mathbf P-\mathbf P^*\rVert_{\mathbf K}}{\lVert\mathbf P^*\rVert_{\mathbf K}},\qquad \lVert\mathbf v\rVert_{\mathbf K} = \sqrt{\mathbf v^{\top}\mathbf K(\mu)\mathbf v}.
$$

  T4 computes it from the definition (`+twistpinn/energyError.m`). T1 uses the energy difference, $e_E = \sqrt{(\Pi(\mathbf P)-\Pi^*)/(-\Pi^*)}$ (`+beampinn/energyNormError.m`); the two agree for linear problems because $\Pi(\mathbf P)-\Pi^* = \tfrac12\lVert\mathbf P-\mathbf P^*\rVert_{\mathbf K}^2$ and $-\Pi^* = \tfrac12\lVert\mathbf P^*\rVert_{\mathbf K}^2$.
- **Field errors** (T1): relative $L^2$ errors of $w$, $\theta$, $M$, $V$ at the Gauss points. $V$ depends on the difference $w'-\theta$ and is the most sensitive.
- **Quantities of interest (QoI)**: tip displacement and strain energy (T4); maximum deflection, end moment, maximum moment and shear, foundation reaction, strain energy (T1).
- Statistics over the test set (200 samples), reported per seed for 3 seeds (0, 1, 2).

## 7. Correctness checks before training

| Check | Content |
|---|---|
| Residual at the full-order solution | $\lVert\mathbf S^{\top}\mathbf R(\mathbf P^*)\rVert/\lVert\mathbf S^{\top}\mathbf F\rVert$ at round-off level |
| Element-wise vs batched residual | the readable element loop (`residualElem.m`) and the batched code agree to $10^{-11}$–$10^{-16}$ |
| Gradient vs central differences | hand-written loss gradients against finite differences in random directions |
| MATLAB vs Python | losses, gradients and predictions of the trained Python networks (fixture files) reproduced to $\le 10^{-10}$ (T4 fixture included; the T1 fixture, 24 MB, is not in the repository) |

Run all checks with `matlab/runAllTests.m`.
