function nBad = test_twistpinn()
%% test_twistpinn  Weak-form discretisation and PINN of T4 (tolerances fixed in advance)
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));
c = twist.context();  d = weakform.discretize(c);  nBad = 0;
data = fullfile(c.beam,'data','v3_elem','T4');
rel = @(x,y) norm(x(:)-y(:))/norm(y(:));
rs = RandStream('mt19937ar','Seed',5);

% 1 discretisation vs exported operators
o = load(fullfile(data,'operators.mat'));
chk('B matrices vs operators.mat', max([rel(d.Bk,o.Bk) rel(d.Bg,o.Bg) rel(d.Ba,o.Ba) rel(d.Bt,o.Bt) rel(d.NU,o.NU)]), 1e-13);
chk('weights, z', max(rel(d.weight,o.weight), rel(d.z,o.z)), 1e-13);
chk('dof tables', double(~(isequal(d.loc,o.loc_idx1) && isequal(d.free(:),o.free_idx1(:)) && numel(d.active)==66)), 0);

% 2 weak form vs group solver, matrix form, batch form
mu = twistpinn.sampleMu(20, rs);  P = randn(rs,20,d.nDOF)*1e-3;
e = zeros(20,4);  s = weakform.fields(d,mu);  RB = weakform.residualBatch(d,s,P);
for i = 1:20
    ref = twist.solveReference(c.prm,c.E,c.nu,c.pU,c.nel, ...
        struct('type','wind','theta',mu(i,2),'U_ref',c.Uref,'z0',mu(i,3)), struct('psi',mu(i,1)));
    [K,F] = weakform.matrices(d,mu(i,:));
    R = weakform.residual(d,mu(i,:),P(i,:)');
    e(i,:) = [rel(K,ref.K) rel(F,ref.F) rel(R,ref.K*P(i,:)'-ref.F) rel(RB(i,:),R)];
end
chk('K vs group solver', max(e(:,1)), 1e-12);
chk('F vs group solver', max(e(:,2)), 1e-12);
chk('element-wise R vs group K P - F', max(e(:,3)), 1e-12);
chk('batched R vs element-wise R', max(e(:,4)), 1e-13);

% 3 FOM test set
t = load(fullfile(data,'test_N200.mat'));
PF = twistpinn.packP(t);  s = weakform.fields(d,t.mu);
R = weakform.residualBatch(d, s, PF);  F = weakform.loadVector(d, s);
chk('residual at FOM solutions (free dofs)', max(vecnorm(R(:,d.free),2,2)./vecnorm(F(:,d.free),2,2)), 1e-9);
PS = weakform.solve(d,t.mu);
chk('weak-form solution vs test_N200', max(vecnorm(PS-PF,2,2)./vecnorm(PF,2,2)), 1e-9);

% 4 weight gradient vs central differences (random directions)
net = pinn.mlpInit([4 96 96 96 66], 0.005, rs);  m = twistpinn.model(net,d);
for md = {'weak','energy'}
    [~,g] = twistpinn.loss(m,mu,md{1});  w = 0;
    for j = 1:5
        v = randn(rs,size(g));  v = v/norm(v);  h = 1e-4;  mp = m;  mn = m;
        mp.net.theta = m.net.theta + h*v;  mn.net.theta = m.net.theta - h*v;
        fd = (twistpinn.loss(mp,mu,md{1}) - twistpinn.loss(mn,mu,md{1}))/(2*h);
        w = max(w, abs(fd - g'*v)/abs(fd));
    end
    chk(['gradient vs central differences, ' md{1}], w, 1e-6);
end

% 5 Python reference. Trained nets nearly satisfy K P = F, so R and the gradients
%   come from cancellation: the ~1e-12 rounding difference between the two Cholesky
%   factors T grows ~1e3 times. The formulas are therefore compared with Python's T;
%   T itself is checked separately and the own-T numbers are printed as INFO.
fx = fullfile(c.beam,'results','T4','matlab','python_fixture.mat');
if ~isfile(fx), fprintf('SKIP  python_fixture.mat missing\n');  nBad = nBad + 1;  return; end
f = load(fx);  names = setdiff(fieldnames(f),{'mu'})';  lab = {'P','R','weak loss','energy loss','weak gradient','energy gradient'};
for useT = [true false]
e = zeros(numel(names),6);
for i = 1:numel(names)
    r = f.(names{i});  m = twistpinn.model(pinn.fromWeights(r.par), d);
    if useT && i == 1, chk('Python: T, scale', max(rel(m.T,r.T), rel(m.scale,r.scale)), 1e-10); end
    if useT, m.T = r.T;  m.scale = r.scale; end
    [vw,gw,Pm] = twistpinn.loss(m,f.mu,'weak');  [ve,ge] = twistpinn.loss(m,f.mu,'energy');
    Rm = weakform.residualBatch(d, weakform.fields(d,f.mu), Pm);
    e(i,:) = [rel(Pm,r.P) rel(Rm,r.R) rel(vw,r.loss_weak) rel(ve,r.loss_energy) ...
        rel(gw,vec(r.g_weak)) rel(ge,vec(r.g_energy))];
end
for j = 1:6
    if useT, chk(['Python: ' lab{j}], max(e(:,j)), 1e-10);
    else, fprintf('INFO  own T: %-41s %.3e\n', lab{j}, max(e(:,j))); end
end
end

    function chk(name, v, tol)
        ok = v <= tol;  nBad = nBad + ~ok;  r0 = {'FAIL','PASS'};
        fprintf('%s  %-46s %.3e (tol %.0e)\n', r0{ok+1}, name, v, tol);
    end
end

function v = vec(par)
q = pinn.fromWeights(par);  v = q.theta;
end
