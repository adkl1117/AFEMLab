%% verify_uniformLoad.m
%
% Regression test: runs the uniform-load test case and checks it
%   (1) against the analytical Timoshenko solution, and
%   (2) against the reference results saved in
%       results/verification_uniformLoad (28 Nov 2026).
% Run this after every change to the code. Every line must say PASS.
%
% Test case: H, section and material from params.json, uniform line load
% q0 = 30 kN/m at alpha = 30 deg, pU = 3, 15 elements.
%
clear; clc; close all;

pathToCane = '../cane';
addpath([pathToCane '/CAGDKernel/CAGDKernel_basisFunctions'], ...
        [pathToCane '/CAGDKernel/CAGDKernel_geometryResolutionRefinement'], ...
        [pathToCane '/generalMath']);
prm = jsondecode(fileread('params.json'));

%% Test case (do not change: the reference values belong to it)
nu  = prm.structure.nu.value;
H   = prm.geometry.H.value;
sec = ellipseSectionProperties(prm.geometry.a0.value/2, prm.geometry.b0.value/2, nu);
E   = equivalentModulus(prm, sec);
G   = E/(2*(1 + nu));

loadCase.type  = 'uniform';
loadCase.q0    = 30e3;
loadCase.alpha = 30;

design.psi = 0;                         % untwisted (the test case)
out = solveStraightTimoshenkoBeam(prm, E, nu, 3, 15, loadCase, design);
ex  = analyticalTimoshenkoCantilever(H, E, G, sec, ...
          loadCase.q0*cosd(loadCase.alpha), loadCase.q0*sind(loadCase.alpha));

%% Reference values saved on 28 Nov 2026 (results/verification_uniformLoad)
ref.ux = 7.759315e-02;   ref.uy = 1.347025e-01;
ref.thy = 5.592579e-04;  ref.thx = -9.888436e-04;
ref.m1 = 4.205766e+08;   ref.m2 = 2.428200e+08;

%% Checks: {name, computed, expected, relative tolerance}
relErr = @(c, e) abs(c - e)/abs(e);
checks = {
  'tip u_x  vs analytical',  out.u(end, 1),   ex.ux,  1e-10
  'tip u_y  vs analytical',  out.u(end, 2),   ex.uy,  1e-10
  'tip th_y vs analytical',  out.rot(end, 2), ex.thy, 1e-10
  'tip th_x vs analytical',  out.rot(end, 1), ex.thx, 1e-10
  'base m_1 vs analytical',  out.mBase(1),    ex.m1,  1e-3
  'base m_2 vs analytical',  out.mBase(2),    ex.m2,  1e-3
  'tip u_x  vs saved',       out.u(end, 1),   ref.ux, 1e-6
  'tip u_y  vs saved',       out.u(end, 2),   ref.uy, 1e-6
  'tip th_y vs saved',       out.rot(end, 2), ref.thy, 1e-6
  'tip th_x vs saved',       out.rot(end, 1), ref.thx, 1e-6
  'base m_1 vs saved',       out.mBase(1),    ref.m1, 1e-6
  'base m_2 vs saved',       out.mBase(2),    ref.m2, 1e-6
};

passFail = {'FAIL', 'PASS'};
nFail = 0;
fprintf('%-26s %14s %14s %10s  %s\n', 'check', 'computed', 'expected', 'rel. err', 'result');
for k = 1:size(checks, 1)
    err = relErr(checks{k, 2}, checks{k, 3});
    ok  = err <= checks{k, 4};
    nFail = nFail + ~ok;
    fprintf('%-26s %14.6e %14.6e %10.2e  %s\n', checks{k, 1}, checks{k, 2}, ...
            checks{k, 3}, err, passFail{ok + 1});
end

% No axial load and no torque: u_z and phi must be zero
zeroOK = max(abs(out.u(:, 3))) < 1e-12 && max(abs(out.rot(:, 3))) < 1e-12;
nFail = nFail + ~zeroOK;
fprintf('%-26s %14s %14s %10s  %s\n', 'u_z = 0 and phi = 0', '', '', '', passFail{zeroOK + 1});

if nFail == 0
    fprintf('\nAll checks PASSED.\n');
else
    fprintf('\n%d check(s) FAILED. The last code change altered the verified results.\n', nFail);
end

