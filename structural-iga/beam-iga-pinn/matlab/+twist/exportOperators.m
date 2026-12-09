function op = exportOperators(c)
% Basis/element loop follows solveStraightTimoshenkoBeam exactly.
H = c.prm.geometry.H.value; pU = c.pU; pR = pU-1;
XiLin = [0 0 1 1]; CPLin = [0 0 0 1; 0 0 H 1];
[XiU, CPU, ~] = degreeElevateBSplineCurve(1, XiLin, CPLin, pU - 1, '');
[XiU, CPU] = knotRefineUniformlyBSplineCurve(c.nel, pU, XiU, CPU, '');
[XiR, CPR, ~] = degreeElevateBSplineCurve(1, XiLin, CPLin, pR - 1, '');
[XiR, CPR] = knotRefineUniformlyBSplineCurve(c.nel, pR, XiR, CPR, '');
nU = size(CPU,1); nR = size(CPR,1); nDOF = 3*nU+3*nR;
dofU = @(i,cpt) 3*(i-1)+cpt;
dofR = @(i,cpt) 3*nU+3*(i-1)+cpt;
[GP,GW] = getGaussPointsAndWeightsOverUnitDomain(pU+1); knots = unique(XiU);
ngp = (length(knots)-1)*length(GP); nLoc = 3*(pU+1)+3*(pR+1);
op.Bk = zeros(2,nLoc,ngp); op.Bg = zeros(2,nLoc,ngp);
op.Ba = zeros(1,nLoc,ngp); op.Bt = zeros(1,nLoc,ngp);
op.NU = zeros(pU+1,ngp); op.NR = zeros(pR+1,ngp);
op.weight = zeros(ngp,1); op.z = zeros(ngp,1);
op.loc_idx1 = zeros(nLoc,ngp); op.ux_idx1 = zeros(pU+1,ngp);
op.uy_idx1 = zeros(pU+1,ngp); op.uz_idx1 = zeros(pU+1,ngp);
op.ph_idx1 = zeros(pR+1,ngp);
k = 0;
for e = 1:length(knots)-1
    xiA = knots(e); xiB = knots(e+1);
    for g = 1:length(GP)
        k = k+1; xi = (xiB-xiA)/2*GP(g)+(xiB+xiA)/2; detJxi = (xiB-xiA)/2;
        sU = findKnotSpan(xi,XiU,nU);
        dRU = computeIGABasisFunctionsAndDerivativesForCurve(sU,pU,xi,XiU,CPU,false,1);
        iU = sU-pU:sU; z = dRU(:,1)'*CPU(iU,3); zXi = dRU(:,2)'*CPU(iU,3);
        NU = dRU(:,1); NUz = dRU(:,2)/zXi;
        sR = findKnotSpan(xi,XiR,nR);
        dRR = computeIGABasisFunctionsAndDerivativesForCurve(sR,pR,xi,XiR,CPR,false,1);
        iR = sR-pR:sR; NR = dRR(:,1); NRz = dRR(:,2)/zXi;
        w = GW(g)*detJxi*zXi;
        ux = dofU(iU,1); uy = dofU(iU,2); uz = dofU(iU,3);
        tx = dofR(iR,1); ty = dofR(iR,2); ph = dofR(iR,3);
        loc = [ux uy uz tx ty ph]; cU = 1:numel(iU); cR = 1:numel(iR);
        oU = numel(iU); oR = numel(iR);
        o = [0 oU 2*oU 3*oU 3*oU+oR 3*oU+2*oR];
        Bk = zeros(2,nLoc); Bk(1,o(5)+cR) = NRz'; Bk(2,o(4)+cR) = -NRz';
        Bg = zeros(2,nLoc); Bg(1,o(1)+cU) = NUz'; Bg(1,o(5)+cR) = -NR';
        Bg(2,o(2)+cU) = NUz'; Bg(2,o(4)+cR) = NR';
        Ba = zeros(1,nLoc); Ba(o(3)+cU) = NUz';
        Bt = zeros(1,nLoc); Bt(o(6)+cR) = NRz';
        op.Bk(:,:,k) = Bk; op.Bg(:,:,k) = Bg; op.Ba(:,:,k) = Ba; op.Bt(:,:,k) = Bt;
        op.NU(:,k) = NU; op.NR(:,k) = NR; op.weight(k) = w; op.z(k) = z;
        op.loc_idx1(:,k) = loc; op.ux_idx1(:,k) = ux; op.uy_idx1(:,k) = uy;
        op.uz_idx1(:,k) = uz; op.ph_idx1(:,k) = ph;
    end
end
op.fixed_idx1 = [dofU(1,1:3) dofR(1,1:3)]; op.free_idx1 = setdiff(1:nDOF,op.fixed_idx1);
op.nDOF = double(nDOF); op.nU = double(nU); op.nR = double(nR);
op.H = H; op.a = c.a; op.b = c.b; op.E = c.E; op.nu = c.nu; op.G = c.E/(2*(1+c.nu));
op.A = c.sec.A; op.As = c.sec.As; op.J = c.sec.J; op.Iyy0 = c.sec.Iyy; op.Ixx0 = c.sec.Ixx;
op.U_ref = c.Uref; op.rho_air = c.prm.wind.rho_air.value; op.kappa = c.prm.wind.kappa.value;
op.f_coriolis = c.prm.wind.f_coriolis.value; op.z_ref = c.prm.wind.z_ref.value;
op.z_min = c.prm.wind.z_min.value; op.CD = c.prm.wind.CD.value;
details = struct('array_layout','B matrices row, local dof, Gauss point; NU/NR and indices basis, Gauss point', ...
    'section','Iyy0 and Ixx0 at zero rotation; angle psi*z/H degrees', ...
    'wind','same formula as group lineLoad.m; all angles in degrees','U_ref_m_per_s',c.Uref);
op.meta = twist.metadata(c,'twist.exportOperators',details);
end
