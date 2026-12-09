function E = equivalentModulus(prm, sec)
%% equivalentModulus
%
% FIRST ESTIMATE of the equivalent Young's modulus of the tower, chosen so
% that an Euler-Bernoulli cantilever with this section and the equivalent
% bulk density has the target first natural frequency:
%
%   f1 = (1.8751^2 / (2 pi)) * sqrt( E*I / (m*H^4) ),   m = rho_bulk * A
%
% solved for E, using the smaller moment of inertia (the first mode bends
% in the soft direction).
%
%  Input :  prm : parameters read from params.json
%           sec : section properties (from ellipseSectionProperties)
%
% Output :    E : equivalent Young's modulus [Pa]
%
% Step 2 (modal analysis with the Timoshenko beam) replaces this by a
% proper calibration, because shear lowers f1 slightly.

H       = prm.geometry.H.value;
rhoBulk = prm.structure.bulk_density.value;
f1      = prm.structure.f1_target.value;
mLine   = rhoBulk*sec.A;                       % mass per metre [kg/m]

E = (2*pi*f1/1.8751^2)^2*mLine*H^4/min(sec.Ixx, sec.Iyy);

end
