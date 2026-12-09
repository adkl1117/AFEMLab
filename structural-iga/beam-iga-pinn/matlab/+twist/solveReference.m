function out = solveReference(prm, E, nu, pU, nElements, loadCase, design)
%% solveStraightTimoshenkoBeam
%
% Straight, vertical, clamped IGA Timoshenko beam in 3D with a twisted
% solid elliptical section (no taper yet), under a line load chosen by the
% load struct (uniform test load or mean wind, see lineLoad.m).
%
%  Input :     prm : parameters read from params.json
%                E : equivalent Young's modulus [Pa]
%               nu : Poisson ratio (G = E/(2(1+nu)), shear coefficient)
%               pU : B-spline degree of the displacements (rotations: pU-1)
%        nElements : number of elements (knot spans) along the height
%         loadCase : load case struct, see lineLoad.m
%           design : design parameters
%                    .psi  total twist of the top relative to the base [deg],
%                          linear over the height: psi(z) = psi * z / H
%
% Output : out, a struct with the material and base section, the solution
%          along the height (z, u, rot) and the base bending moment
%
% Kinematics (small rotations, point (x,y) of the section):
%   axial strain  eps   = u_z' - x*th_y' + y*th_x'
%   shear strains gam_x = u_x' - th_y
%                 gam_y = u_y' + th_x
%   torsion       phi'
% Bending curvature kappa = [th_y'; -th_x'], section stiffness
%   D = E*[Iyy Ixy; Ixy Ixx],  Iyy = int x^2 dA,  Ixx = int y^2 dA
%
% Locking-free choice: rotations use one degree lower (and one continuity
% lower) than displacements on the same knots, so u' and th live in the
% same space and the discrete shear strain can become exactly zero.
%
% The section properties are evaluated at every integration point with
% ellipseSectionProperties, rotated by the local twist psi(z). The twist
% makes Ixy nonzero and couples bending in x and y through D(z).
% Neglected: the extra coupling terms of pre-twisted beam theory, which
% depend on the twist rate psi' = psi/H (assumption [A]).
%
% Reuses from cane: findKnotSpan, computeIGABasisFunctionsAndDerivativesForCurve,
% degreeElevateBSplineCurve, knotRefineUniformlyBSplineCurve,
% getGaussPointsAndWeightsOverUnitDomain (cane must be on the path)

%% 1. Geometry and discretisation
H = prm.geometry.H.value;              % height [m]
pR = pU - 1;                           % degree of rotations

% Same straight line, refined twice: once at degree pU, once at degree pR.
% Elevate first, then insert knots (k-refinement), so both spaces have
% maximum smoothness and identical element boundaries.
XiLin = [0 0 1 1];
CPLin = [0 0 0 1
         0 0 H 1];
[XiU, CPU, ~] = degreeElevateBSplineCurve(1, XiLin, CPLin, pU - 1, '');
[XiU, CPU]    = knotRefineUniformlyBSplineCurve(nElements, pU, XiU, CPU, '');
[XiR, CPR, ~] = degreeElevateBSplineCurve(1, XiLin, CPLin, pR - 1, '');
[XiR, CPR]    = knotRefineUniformlyBSplineCurve(nElements, pR, XiR, CPR, '');
nU = size(CPU, 1);   nR = size(CPR, 1);

% Global DOF layout: [u_x u_y u_z] for every displacement control point,
% then [th_x th_y phi] for every rotation control point
nDOF   = 3*nU + 3*nR;
dofU   = @(i, c) 3*(i - 1) + c;        % c = 1,2,3 -> u_x, u_y, u_z
dofR   = @(i, c) 3*nU + 3*(i - 1) + c; % c = 1,2,3 -> th_x, th_y, phi

%% 2. Cross section geometry and material
a = prm.geometry.a0.value/2;           % semi-axis along x [m] (major, angle 0)
b = prm.geometry.b0.value/2;           % semi-axis along y [m]
G = E/(2*(1 + nu));                    % shear modulus [Pa]
psiFun = @(z) design.psi*z/H;          % twist of the section at height z [deg]

%% 3. Load: line load q_x(z), q_y(z) [N/m] from the chosen load case
[qx, qy, loadInfo] = lineLoad(loadCase, prm, a, b, psiFun);
qz = @(z) 0*z;
mt = @(z) 0*z;                         % distributed torque

%% 4. Assembly
K = zeros(nDOF);  F = zeros(nDOF, 1);
[GP, GW] = getGaussPointsAndWeightsOverUnitDomain(pU + 1);
knots = unique(XiU);

for e = 1:length(knots) - 1
    xiA = knots(e);  xiB = knots(e + 1);
    for g = 1:length(GP)
        xi     = (xiB - xiA)/2*GP(g) + (xiB + xiA)/2;
        detJxi = (xiB - xiA)/2;

        % Displacement basis (also used for the geometry mapping)
        sU  = findKnotSpan(xi, XiU, nU);
        dRU = computeIGABasisFunctionsAndDerivativesForCurve(sU, pU, xi, XiU, CPU, false, 1);
        iU  = sU - pU : sU;
        z   = dRU(:, 1)'*CPU(iU, 3);
        zXi = dRU(:, 2)'*CPU(iU, 3);          % dz/dxi
        NU  = dRU(:, 1);   NUz = dRU(:, 2)/zXi;

        % Rotation basis
        sR  = findKnotSpan(xi, XiR, nR);
        dRR = computeIGABasisFunctionsAndDerivativesForCurve(sR, pR, xi, XiR, CPR, false, 1);
        iR  = sR - pR : sR;
        NR  = dRR(:, 1);   NRz = dRR(:, 2)/zXi;

        w = GW(g)*detJxi*zXi;                 % weight for dz

        % Section properties at this height, rotated by the local twist
        sec = ellipseSectionProperties(a, b, nu, psiFun(z));
        D   = E*[sec.Iyy sec.Ixy; sec.Ixy sec.Ixx];

        % Local DOF indices
        ux = dofU(iU, 1); uy = dofU(iU, 2); uz = dofU(iU, 3);
        tx = dofR(iR, 1); ty = dofR(iR, 2); ph = dofR(iR, 3);
        loc  = [ux uy uz tx ty ph];
        nLoc = numel(loc);
        cU = 1:numel(iU);  cR = 1:numel(iR);
        oU = numel(iU);    oR = numel(iR);

        % B-matrices: rows = strain components, cols = local DOFs
        % column blocks: [ux | uy | uz | tx | ty | ph]
        o = [0, oU, 2*oU, 3*oU, 3*oU + oR, 3*oU + 2*oR];

        Bk = zeros(2, nLoc);                  % curvature [th_y'; -th_x']
        Bk(1, o(5) + cR) =  NRz';
        Bk(2, o(4) + cR) = -NRz';

        Bg = zeros(2, nLoc);                  % shear [u_x' - th_y; u_y' + th_x]
        Bg(1, o(1) + cU) =  NUz';
        Bg(1, o(5) + cR) = -NR';
        Bg(2, o(2) + cU) =  NUz';
        Bg(2, o(4) + cR) =  NR';

        Ba = zeros(1, nLoc);  Ba(o(3) + cU) = NUz';   % axial u_z'
        Bt = zeros(1, nLoc);  Bt(o(6) + cR) = NRz';   % torsion phi'

        Ke = Bk'*D*Bk + G*sec.As*(Bg'*Bg) + E*sec.A*(Ba'*Ba) + G*sec.J*(Bt'*Bt);
        K(loc, loc) = K(loc, loc) + Ke*w;

        % Consistent load vector
        F(ux) = F(ux) + NU*qx(z)*w;
        F(uy) = F(uy) + NU*qy(z)*w;
        F(uz) = F(uz) + NU*qz(z)*w;
        F(ph) = F(ph) + NR*mt(z)*w;
    end
end

%% 5. Boundary conditions: clamped base
% Open knot vectors interpolate at the ends, so fixing the FIRST control
% point of each field gives u(0) = 0 and th(0) = 0.
fixed = [dofU(1, 1:3) dofR(1, 1:3)];
free  = setdiff(1:nDOF, fixed);

%% 6. Solve
d = zeros(nDOF, 1);
d(free) = K(free, free) \ F(free);
dU = reshape(d(1:3*nU), 3, nU)';            % [u_x u_y u_z] per control point
dR = reshape(d(3*nU + 1:end), 3, nR)';      % [th_x th_y phi] per control point

%% 7. Postprocessing
nPlot = 101;  xiPlot = linspace(0, 1, nPlot);
zPlot = zeros(nPlot, 1);  uPlot = zeros(nPlot, 3);  rPlot = zeros(nPlot, 3);
for k = 1:nPlot
    sU = findKnotSpan(xiPlot(k), XiU, nU);
    NU = computeIGABasisFunctionsAndDerivativesForCurve(sU, pU, xiPlot(k), XiU, CPU, false, 0);
    sR = findKnotSpan(xiPlot(k), XiR, nR);
    NR = computeIGABasisFunctionsAndDerivativesForCurve(sR, pR, xiPlot(k), XiR, CPR, false, 0);
    zPlot(k)    = NU'*CPU(sU - pU:sU, 3);
    uPlot(k, :) = NU'*dU(sU - pU:sU, :);
    rPlot(k, :) = NR'*dR(sR - pR:sR, :);
end

% Base bending moment from the rotation field: m = D*kappa at z = 0
secBase = ellipseSectionProperties(a, b, nu, psiFun(0));
DBase   = E*[secBase.Iyy secBase.Ixy; secBase.Ixy secBase.Ixx];
sR  = findKnotSpan(0, XiR, nR);
dRR = computeIGABasisFunctionsAndDerivativesForCurve(sR, pR, 0, XiR, CPR, false, 1);
sU  = findKnotSpan(0, XiU, nU);
dRU = computeIGABasisFunctionsAndDerivativesForCurve(sU, pU, 0, XiU, CPU, false, 1);
zXi0 = dRU(:, 2)'*CPU(sU - pU:sU, 3);
thz0 = (dRR(:, 2)/zXi0)'*dR(sR - pR:sR, :);    % [th_x' th_y' phi'] at base
mBase = DBase*[thz0(2); -thz0(1)];

%% 8. Collect output
out.H = H;  out.a = a;  out.b = b;  out.E = E;  out.G = G;  out.nu = nu;
out.secBase = secBase;
out.nElements = length(knots) - 1;  out.pU = pU;  out.pR = pR;  out.nDOF = nDOF;
out.z = zPlot;  out.u = uPlot;  out.rot = rPlot;  out.mBase = mBase;
out.loadCase = loadCase;  out.loadInfo = loadInfo;  out.qx = qx;  out.qy = qy;
out.design = design;  out.psiFun = psiFun;
out.K = K; out.F = F; out.d = d; out.dU = dU; out.dR = dR; out.fixed_idx1 = fixed; out.free_idx1 = free; out.energy = 0.5*d'*K*d;

end

