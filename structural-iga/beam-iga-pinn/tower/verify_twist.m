%% verify_twist.m
%
% Checks of the twisted beam. There is no analytical solution for the
% twisted tower, so the model is tested with properties it must have:
%
%   1. psi = 0 reproduces the saved untwisted wind results (28 Nov 2026)
%   2. a circular section (a = b) gives the same result for any twist
%   3. the base moment equals the equilibrium value int q(z) z dz
%      (on a fine mesh, pU = 4 with 60 elements, see the note there)
%   4. wind from theta and theta + 180 deg gives exactly opposite results
%   5. the rotated section formula (Iyy, Ixx, Ixy) agrees with a direct
%      numerical integration over the rotated ellipse
%
% Run this together with verify_uniformLoad.m after every change.
% Every line must say PASS.
%
clear; clc; close all;

pathToCane = '../cane';
addpath([pathToCane '/CAGDKernel/CAGDKernel_basisFunctions'], ...
        [pathToCane '/CAGDKernel/CAGDKernel_geometryResolutionRefinement'], ...
        [pathToCane '/generalMath']);
prm = jsondecode(fileread('params.json'));

nu  = prm.structure.nu.value;
H   = prm.geometry.H.value;
a   = prm.geometry.a0.value/2;
b   = prm.geometry.b0.value/2;
sec = ellipseSectionProperties(a, b, nu);
E   = equivalentModulus(prm, sec);
pU  = 3;  nEl = 15;

wind.type = 'wind';  wind.theta = 30;  wind.U_ref = 40;  wind.z0 = 0.05;

passFail = {'FAIL', 'PASS'};
nFail = 0;
relErr = @(c, e) max(abs(c(:) - e(:)))/max(abs(e(:)));
fprintf('%-46s %10s  %s\n', 'check', 'rel. err', 'result');

%% 1. psi = 0 reproduces the saved untwisted wind results
design.psi = 0;
out = solveStraightTimoshenkoBeam(prm, E, nu, pU, nEl, wind, design);
ref = [7.325287e-02, 1.272598e-01, 3.817056e+08, 2.203778e+08];
val = [out.u(end, 1), out.u(end, 2), out.mBase(1), out.mBase(2)];
names = {'tip u_x', 'tip u_y', 'base m_1', 'base m_2'};
for k = 1:4
    err = relErr(val(k), ref(k));  ok = err <= 1e-6;  nFail = nFail + ~ok;
    fprintf('%-46s %10.2e  %s\n', ['1. psi = 0, ' names{k} ' vs saved'], err, passFail{ok + 1});
end

%% 2. Circle: the twist must not change anything
prmC = prm;  prmC.geometry.b0.value = prm.geometry.a0.value;
secC = ellipseSectionProperties(a, a, nu);
EC   = equivalentModulus(prmC, secC);
design.psi = 0;
outC0 = solveStraightTimoshenkoBeam(prmC, EC, nu, pU, nEl, wind, design);
for psi = [120 240]
    design.psi = psi;
    outC = solveStraightTimoshenkoBeam(prmC, EC, nu, pU, nEl, wind, design);
    err = relErr([outC.u outC.rot], [outC0.u outC0.rot]);
    ok = err <= 1e-10;  nFail = nFail + ~ok;
    fprintf('%-46s %10.2e  %s\n', sprintf('2. circle, psi = %d vs psi = 0 (all fields)', psi), ...
            err, passFail{ok + 1});
end

%% 3. Equilibrium of the base moment, twisted tower
% The base moment comes from a derivative of the rotations, so it converges
% more slowly than the displacements. With twist the load varies more along
% the height: on the default mesh (pU = 3, 15 elements) the error is ~3e-2.
% It converges under refinement (pU = 3: order 2; pU = 4: order ~3), so the
% check uses a mesh that is fine enough for a tight tolerance.
design.psi = 240;
out = solveStraightTimoshenkoBeam(prm, E, nu, 4, 60, wind, design);
zq = linspace(0, H, 40001);
mEq = [trapz(zq, out.qx(zq).*zq), trapz(zq, out.qy(zq).*zq)];
for k = 1:2
    err = relErr(out.mBase(k), mEq(k));  ok = err <= 1e-4;  nFail = nFail + ~ok;
    fprintf('%-46s %10.2e  %s\n', sprintf('3. psi = 240, base m_%d vs int q z dz', k), ...
            err, passFail{ok + 1});
end

% back to the default mesh for check 4
out = solveStraightTimoshenkoBeam(prm, E, nu, pU, nEl, wind, design);

%% 4. Symmetry: theta + 180 deg gives the opposite response
design.psi = 240;
windOpp = wind;  windOpp.theta = wind.theta + 180;
outOpp = solveStraightTimoshenkoBeam(prm, E, nu, pU, nEl, windOpp, design);
err = relErr([outOpp.u outOpp.rot], -[out.u out.rot]);
ok = err <= 1e-10;  nFail = nFail + ~ok;
fprintf('%-46s %10.2e  %s\n', '4. psi = 240, theta + 180 gives -u (all fields)', err, passFail{ok + 1});

%% 5. Rotated section formula vs direct numerical integration
% Ellipse in polar-like coordinates: x' = r a cos t, y' = r b sin t,
% dA = a b r dr dt, then rotated by the angle. Gauss in r (exact for the
% cubic integrand), trapezoidal rule in t (exact for these trig products).
[gr, wr] = getGaussPointsAndWeightsOverUnitDomain(4);
r  = (gr + 1)/2;  wr = wr/2;
nt = 64;  t = (0:nt - 1)*2*pi/nt;  wt = 2*pi/nt;
[R, T] = meshgrid(r, t);  W = wt*(ones(nt, 1)*wr(:)').*(a*b*R);
for ang = [30 77 120 240]
    xs = R*a.*cos(T);  ys = R*b.*sin(T);
    x  = cosd(ang)*xs - sind(ang)*ys;
    y  = sind(ang)*xs + cosd(ang)*ys;
    num = [sum(sum(W.*x.^2)), sum(sum(W.*y.^2)), sum(sum(W.*x.*y))];
    s   = ellipseSectionProperties(a, b, nu, ang);
    err = relErr([s.Iyy s.Ixx s.Ixy], num);
    ok = err <= 1e-10;  nFail = nFail + ~ok;
    fprintf('%-46s %10.2e  %s\n', sprintf('5. Iyy, Ixx, Ixy at %d deg vs integration', ang), ...
            err, passFail{ok + 1});
end

if nFail == 0
    fprintf('\nAll checks PASSED.\n');
else
    fprintf('\n%d check(s) FAILED.\n', nFail);
end
