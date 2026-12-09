# Beam IGA-PINN (T1 straight beam, T4 twisted tower) — MATLAB

[中文说明](README.zh.md)

Isogeometric (IGA) full-order models and **IGA-PINN** surrogates for two parametrised Timoshenko beam problems, in MATLAB:

| Case | Problem | Parameters $\mu$ | DOFs | Best surrogate (test set) |
|---|---|---|---|---|
| **T1** | non-dimensional tapered Timoshenko beam on a Winkler foundation, clamped–pinned | taper $r$, shear parameter $\hat\phi$, foundation stiffness $\hat k$, load slope $a$ | 86 free | energy-form IGA-PINN: median $w$ error 7.4e-4 – 8.2e-4 (3 seeds), passes criterion G2 |
| **T4** | 180 m wind-loaded tower with a twisted elliptic section, 3D Timoshenko beam, clamped base | total twist $\psi$, wind direction $\theta$, roughness $z_0$ | 105 (66 active) | energy-form IGA-PINN: mean energy-norm error 0.29 % (3 seeds) |

An IGA-PINN is a neural network $\mu\mapsto$ B-spline control values $\mathbf P(\mu)$, trained **without labels** on the discrete potential energy $\Pi(\mathbf P;\mu)=\tfrac12\mathbf P^{\top}\mathbf K(\mu)\mathbf P-\mathbf F(\mu)^{\top}\mathbf P$ (energy form) or on the discrete weak-form residual $\mathbf K\mathbf P-\mathbf F$ (weak form) of the full-order model.

## Documentation

| Document | Content |
|---|---|
| [docs/method.md](docs/method.md) | the shared method: energy → weak form → discrete residual, network, output whitening, energy vs weak loss with gradients, metrics, checks |
| [docs/T1_straight_beam.md](docs/T1_straight_beam.md) | T1: full derivation, mesh and verification, data, IGA-PINN details, results, Deep Ritz (experimental), file map |
| [docs/T4_twisted_tower.md](docs/T4_twisted_tower.md) | T4: tower model, section and wind load, 3D weak form, DOF reduction, IGA-PINN details, results, file map |
| [conventions.md](conventions.md) | symbols, non-dimensionalisation and sign conventions of T1, data file format |

Chinese versions: `docs/*.zh.md`.

## Layout

```
beam-iga-pinn/
  README.md, README.zh.md
  params.json          T1 (and T2) parameters, mesh, training settings; each data file stores its SHA-256
  conventions.md
  docs/                method, T1, T4 (English + Chinese)
  matlab/
    setupPaths.m       adds cane and this code base to the path
    runAllTests.m      runs every check and prints a summary
    +pinn/             physics-free network core: init, forward, hand-written backward, Adam
    +iga/ +timo/ +beamio/ +util/ +canebase/    T1 full-order IGA solver, data I/O, cane cross-check
    +beampinn/         T1 IGA-PINN (energy / weak / data / hybrid losses; T2 support in the same code)
    +deepritz/         T1 Deep Ritz (experimental)
    +collocpinn/       T1 collocation PINN (smoke runs only)
    +twist/            T4 project settings, operator export, reference-solve wrapper
    +weakform/         T4 matrix-free weak form (K*P, F, R)
    +twistpinn/        T4 IGA-PINN (energy / weak losses)
    scripts/           data generation, verification studies, training and evaluation entry points
    tests/             unit tests and pre-training checks
  tower/               the group's T4 tower model, unchanged (section, modulus, wind load, solver, params.json)
  data/v3_elem/        T1 datasets (train/val/test/extrap/ampfit), operators, check data; T4/ datasets
  results/
    amp_fit_T1.json    amplitude coefficients of the T1 output map (needed for training and evaluation)
    runs_matlab/       trained T1 networks (energy, weak; seeds 0-2) and metrics.json
    T4/matlab/         trained T4 networks (energy, weak; seeds 0-2), metrics.json, PyTorch fixture
    T0_checks.mat, locking.mat   outputs of runT0 / runLocking read by the tests
```

## Requirements

- **MATLAB R2025b** (developed and tested). Toolboxes: Optimization (`fminunc`, L-BFGS stage of T1), Statistics and Machine Learning (`sobolset`), Deep Learning (`dlarray` / `dlgradient`, Deep Ritz only). The IGA-PINN networks themselves use plain matrices and a hand-written backward pass.
- **cane Multiphysics** (Andreas Apostolatos, TUM; BSD-type licence), for B-spline basis functions, knot refinement, degree elevation and Gauss rules. cane is **not** part of this repository. `matlab/setupPaths.m` looks for it, in this order:
  1. the environment variable `CANE_PATH`, e.g. `setenv('CANE_PATH','D:\src\cane')` before calling `setupPaths`;
  2. `<repository root>/third_party/cane`;
  3. a folder `cane` next to the repository folder.

  Functions used: `findKnotSpan`, `computeIGABasisFunctionsAndDerivativesForCurve`, `computeBSplineBasisFunctionsAndDerivativesForCurve`, `degreeElevateBSplineCurve`, `knotRefineBSplineCurve`, `knotRefineUniformlyBSplineCurve`, `getGaussPointsAndWeightsOverUnitDomain`, `getBinomialCoefficients`, and, for the cross-checks only, cane's 2D Timoshenko/Bernoulli beam solver (`isogeometricBeamAnalysis`) and `equationSystemSolvers`.

## Quick start

```matlab
setenv('CANE_PATH', 'D:\path\to\cane');          % if cane is not found automatically
cd structural-iga/beam-iga-pinn/matlab
runAllTests                                       % 8 checks, a few minutes; all should PASS

% T1: evaluate a trained network on the test set
setupPaths;  b = beampinn.problem('T1');
q = load('../results/runs_matlab/t1_energy_s0/model.mat');
r = beampinn.evaluate(struct('b',b,'net',q.net,'p',q.p), 'test');
fprintf('w median %.2e, max %.2e\n', r.w.median, r.w.max)    % 8.24e-04, 3.43e-03

% T4: test-set errors of all trained networks (MATLAB and PyTorch weights)
addpath scripts;  T4pinnEvaluate

% Training (single thread)
pinnTrainAll('T1', {'energy'}, 0)                 % about 20 min; skips runs that already exist
T4pinnTrain({'energy',0})                         % about 2-3 min; overwrites results/T4/matlab/energy_seed0.*
```

`runAllTests` was run on this repository copy (MATLAB R2025b, Windows): 8/8 PASS. Without the 24 MB T1 Python fixture (not included), `test_beampinn` checks the T1 loss gradients against finite differences instead of against PyTorch.

## What is not included

- The PyTorch implementation of the IGA-PINN (the reference the MATLAB port was checked against) and the data-only / Gaussian-process baselines.
- T2 (tensionless foundation) data and runs; the code in `+beampinn`, `+timo` supports T2.
- Reference solutions on the fine mesh (`ref_T1_*`, regenerate with `scripts/genReference.m`) and the T1 PyTorch fixture.
- Trained Deep Ritz models (the runs were stopped; see the T1 document, Section 4).

## Credits

- The T4 tower model in `tower/` and the element loops that the T1 solver follows (`tower/solveStraightTimoshenkoBeam.m`) are by the AFEM Lab structural group (TUM, winter semester 2026/27).
- This product includes cane Multiphysics technology (© 2016 Andreas Apostolatos, Chair of Structural Analysis, TUM), used as an external dependency.
- Course: Advanced Finite Element Methods Lab, TUM, lecturer Andreas Apostolatos.
