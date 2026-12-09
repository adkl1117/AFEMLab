function d = discretize(c)
%% weakform.discretize  Galerkin discretisation of the twisted-tower weak form (T4)
%
% Weak form: find (u,th) with clamped base such that for all admissible
% test functions (v,eta)
%   int  dkap' D kap + G As dgam' gam + E A deps eps + G J dphi' phi'  dz
%     =  int  qx dux + qy duy  dz ,                 z in (0,H)
%   kap = [th_y'; -th_x'],  gam = [ux' - th_y; uy' + th_x],  eps = uz'
%   D   = E [Iyy Ixy; Ixy Ixx](psi z/H)
% The free end (zero moment and shear) is a natural condition.
%
% Trial = test space (Bubnov-Galerkin): B-splines, degree pU for u and
% pU-1 for th on the same knots (no shear locking).
%
% Output: struct d with, for every Gauss point g (element by element),
%   Bk(2,nLoc,g) Bg(2,nLoc,g) Ba(1,nLoc,g) Bt(1,nLoc,g), NU(:,g),
%   weight(g), z(g), loc(:,g), elem(g), and the global dof tables.
H = c.prm.geometry.H.value;  pU = c.pU;  pR = pU - 1;

% 1. Knot vectors and control points (k-refinement with cane)
Xi0 = [0 0 1 1];  CP0 = [0 0 0 1; 0 0 H 1];
[XiU, CPU, ~] = degreeElevateBSplineCurve(1, Xi0, CP0, pU - 1, '');
[XiU, CPU]    = knotRefineUniformlyBSplineCurve(c.nel, pU, XiU, CPU, '');
[XiR, CPR, ~] = degreeElevateBSplineCurve(1, Xi0, CP0, pR - 1, '');
[XiR, CPR]    = knotRefineUniformlyBSplineCurve(c.nel, pR, XiR, CPR, '');
nU = size(CPU,1);  nR = size(CPR,1);

% 2. Degree-of-freedom table: [ux uy uz] per u control point, then [thx thy phi]
dofU = @(i,k) 3*(i-1) + k;
dofR = @(i,k) 3*nU + 3*(i-1) + k;
d.nDOF = 3*nU + 3*nR;  d.nU = nU;  d.nR = nR;
d.fixed = [dofU(1,1:3) dofR(1,1:3)];            % essential BC: v = eta = 0 at z = 0
d.free  = setdiff(1:d.nDOF, d.fixed);
k = mod(d.free - 1, 3) + 1;                     % 3 = uz or phi: unloaded, decoupled
d.active = d.free(k ~= 3);

% 3. Gauss points and basis functions, element by element
[GP, GW] = getGaussPointsAndWeightsOverUnitDomain(pU + 1);
knots = unique(XiU);  nEl = numel(knots) - 1;  nGP = numel(GP);  n = nEl*nGP;
nu = pU + 1;  nr = pR + 1;  nLoc = 3*nu + 3*nr;
d.nEl = nEl;  d.nGP = nGP;  d.n = n;
d.Bk = zeros(2,nLoc,n);  d.Bg = zeros(2,nLoc,n);
d.Ba = zeros(1,nLoc,n);  d.Bt = zeros(1,nLoc,n);
d.NU = zeros(nu,n);  d.weight = zeros(n,1);  d.z = zeros(n,1);
d.loc = zeros(nLoc,n);  d.elem = zeros(n,1);
d.ux = zeros(nu,n);  d.uy = zeros(nu,n);
cU = 1:nu;  cR = 1:nr;
o = [0 nu 2*nu 3*nu 3*nu+nr 3*nu+2*nr];         % column blocks ux uy uz thx thy phi
g = 0;
for e = 1:nEl
    for q = 1:nGP
        g = g + 1;
        J  = (knots(e+1) - knots(e))/2;
        xi = J*GP(q) + (knots(e+1) + knots(e))/2;
        sU = findKnotSpan(xi, XiU, nU);  iU = sU-pU:sU;
        R  = computeIGABasisFunctionsAndDerivativesForCurve(sU,pU,xi,XiU,CPU,false,1);
        zXi = R(:,2)'*CPU(iU,3);
        N = R(:,1);  Nz = R(:,2)/zXi;
        sR = findKnotSpan(xi, XiR, nR);  iR = sR-pR:sR;
        S  = computeIGABasisFunctionsAndDerivativesForCurve(sR,pR,xi,XiR,CPR,false,1);
        M = S(:,1);  Mz = S(:,2)/zXi;

        d.Bk(1, o(5)+cR, g) =  Mz;                        % th_y'
        d.Bk(2, o(4)+cR, g) = -Mz;                        % -th_x'
        d.Bg(1, o(1)+cU, g) =  Nz;  d.Bg(1, o(5)+cR, g) = -M;
        d.Bg(2, o(2)+cU, g) =  Nz;  d.Bg(2, o(4)+cR, g) =  M;
        d.Ba(1, o(3)+cU, g) =  Nz;
        d.Bt(1, o(6)+cR, g) =  Mz;
        d.NU(:,g) = N;
        d.z(g) = R(:,1)'*CPU(iU,3);
        d.weight(g) = GW(q)*J*zXi;
        d.elem(g) = e;
        d.ux(:,g) = dofU(iU,1);  d.uy(:,g) = dofU(iU,2);
        d.loc(:,g) = [d.ux(:,g)' d.uy(:,g)' dofU(iU,3) dofR(iR,1) dofR(iR,2) dofR(iR,3)]';
    end
end

% 4. Constants of the group model
d.H = H;  d.a = c.a;  d.b = c.b;  d.E = c.E;  d.G = c.E/(2*(1 + c.nu));
d.A = c.sec.A;  d.As = c.sec.As;  d.J = c.sec.J;
d.Iyy0 = c.sec.Iyy;  d.Ixx0 = c.sec.Ixx;
w = c.prm.wind;
d.Uref = c.Uref;  d.rho = w.rho_air.value;  d.f = w.f_coriolis.value;
d.zRef = w.z_ref.value;  d.zMin = w.z_min.value;  d.CD = w.CD.value;

% 5. The same operators as global (n x nDOF) matrices: row g maps all control
%    values to the strain / displacement at Gauss point g (batched residual).
m = {'K1','K2','G1','G2','AX','TO','UX','UY'};
for i = 1:numel(m), d.(m{i}) = zeros(n, d.nDOF); end
for g = 1:n
    l = d.loc(:,g);
    d.K1(g,l) = d.Bk(1,:,g);  d.K2(g,l) = d.Bk(2,:,g);
    d.G1(g,l) = d.Bg(1,:,g);  d.G2(g,l) = d.Bg(2,:,g);
    d.AX(g,l) = d.Ba(1,:,g);  d.TO(g,l) = d.Bt(1,:,g);
    d.UX(g,d.ux(:,g)) = d.NU(:,g);  d.UY(g,d.uy(:,g)) = d.NU(:,g);
end
end
