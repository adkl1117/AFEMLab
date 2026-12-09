function nBad = test_beampinn()
%% test_beampinn  T1/T2 weak form, IGA-PINN and collocation PINN (tolerances fixed in advance)
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  setupPaths();  nBad = 0;
rel = @(x,y) norm(x(:)-y(:))/norm(y(:));
fx = fullfile(fileparts(beamio.dataDir('v3_elem')),'..','results','runs_matlab','python_fixture.mat');
% The Python fixture (24 MB) is not in the repository: without it only the MATLAB-internal
% checks run. Cases without data (T2 in the public repository) are skipped.
hasFx = isfile(fx);
if hasFx, fx = load(fx); else, fprintf('SKIP  Python fixture missing: MATLAB-vs-Python checks skipped\n'); end
rs = RandStream('mt19937ar','Seed',5);
cases = {'T1','T2'};
cases = cases(cellfun(@(c) isfile(fullfile(beamio.dataDir('v3_elem'),sprintf('ds_%s_test_v2.mat',c))), cases));
for cs = cases
    b = beampinn.problem(cs{1});  t = beampinn.dataset(cs{1},'test');
    f = beampinn.fields(b,t.MU);  R = beampinn.residualBatch(b,f,t.P);
    n = numel(b.free);  scl = beampinn.residualBatch(b,f,0*t.P)*b.T;
    chk([cs{1} ' residual at FOM solutions'], max(vecnorm(R*b.T,2,2)./vecnorm(scl,2,2)), 1e-7);
    P = t.P(1:20,:).*(1 + 0.1*randn(rs,20,b.ops.ndof));  mu = t.MU(1:20,:);  e = zeros(20,2);
    RB = beampinn.residualBatch(b,beampinn.fields(b,mu),P);
    for i = 1:20
        RE = beampinn.residual(b,mu(i,:),P(i,:)');
        sec = timo.section(mu(i,:),cs{1});  fl = timo.fields(b.ops,sec);  chi = 1;
        if strcmp(cs{1},'T2'), chi = double(b.ops.B0*P(i,1:b.ops.nw)' > 0); end
        [K,F] = timo.assembleElem(b.ops.grid,fl,chi);
        e(i,:) = [rel(RE,K*P(i,:)'-F) rel(RB(i,:),RE)];
    end
    chk([cs{1} ' element-wise R vs timo K P - f'], max(e(:,1)), 1e-11);
    chk([cs{1} ' batched R vs element-wise R'], max(e(:,2)), 1e-11);
    for sch = {'E','A'}
        p = beampinn.param(b,sch{1},'fit');
        chk([cs{1} ' basis ' sch{1} ': Q0inv*Q0 = I'], norm(p.Q0inv*p.Q0 - eye(n),'fro')/sqrt(n), 1e-7);
    end
end
% Loss gradients against central differences (independent of the Python fixture)
b = beampinn.problem('T1');  m = struct('b',b,'p',beampinn.param(b,'E','fit'));
m.net = pinn.mlpInit([4 64 64 numel(b.free)], 0.05, RandStream('mt19937ar','Seed',3));
mu = beamio.unitToMu(b.prm, rand(rs,16,4), 'T1');  th0 = m.net.theta;
for md = {'energy','weak'}
    [~,g] = beampinn.loss(m,mu,md{1});  e = zeros(10,1);
    for j = 1:10
        dd = randn(rs,size(th0));  dd = dd/norm(dd);  h = 1e-5;
        m.net.theta = th0 + h*dd;  vp = beampinn.loss(m,mu,md{1});
        m.net.theta = th0 - h*dd;  vm = beampinn.loss(m,mu,md{1});
        m.net.theta = th0;  fd = (vp - vm)/(2*h);  e(j) = abs(fd - g'*dd)/max(abs(fd),realmin);
    end
    chk(['T1 ' md{1} ' gradient vs differences (10 dirs)'], max(e), 1e-6);
end
if ~hasFx, return; end
names = setdiff(fieldnames(fx),{'colloc'})';
for nm = names
    r = fx.(nm{1});  b = beampinn.problem(r.case);
    m = struct('b',b,'net',pinn.fromWeights(r.par));
    m.p = struct('scheme',r.scheme,'amp',r.amp,'coef',r.coef,'kbar',r.kbar,'Q0',r.Q0,'Q0inv',r.Q0inv,'nu',r.nu(:));
    tr = struct('MU',r.tr_mu,'P',r.tr_P);
    P = beampinn.predict(m,r.mu);
    chk([nm{1} ' P'], rel(P,r.P), 1e-10);
    chk([nm{1} ' R (K P - f, scaled by f)'], norm(beampinn.residualBatch(b,beampinn.fields(b,r.mu),P) - r.R,'fro')/norm(beampinn.residualBatch(b,beampinn.fields(b,r.mu),0*P),'fro'), 1e-8);
    for md = {'energy','smooth','weak','data'}
        if strcmp(md{1},'smooth')
            [v,g] = beampinn.loss(m,r.mu,'energy',tauFactor=1e-2);
        else
            [v,g] = beampinn.loss(m,r.mu,md{1},tr=tr);
        end
        chk([nm{1} ' loss ' md{1}], rel(v,r.(['loss_' md{1}])), 1e-7);
        chk([nm{1} ' gradient ' md{1}], rel(g,vec(r.(['g_' md{1}]))), 1e-5);
    end
    e = beampinn.errors(b,r.test_mu,beampinn.predict(m,r.test_mu),r.test_P);
    chk([nm{1} ' test w errors'], rel(e.w,r.test_w_err), 1e-7);
end
q = fx.colloc;  m = struct('b',beampinn.problem('T1'),'net',pinn.fromWeights(q.par),'sc',q.sc');
[v,g] = collocpinn.terms(m,q.xi,q.mu,[q.lam(:)' 0],[],[]);
chk('colloc residual terms', rel(v(1:4),q.terms), 1e-10);
chk('colloc gradient', rel(g,vec(q.g)), 1e-9);
tr = beampinn.dataset('T1','train_N20');  l = [1 2 3 4 5];
[~,g] = collocpinn.terms(m,q.xi,q.mu,l,tr,[]);  d = randn(rs,size(g));  d = d/norm(d);  h = 1e-5;
mp = m;  mp.net.theta = m.net.theta + h*d;  mn = m;  mn.net.theta = m.net.theta - h*d;
fd = (sum(l.*collocpinn.terms(mp,q.xi,q.mu,l,tr)) - sum(l.*collocpinn.terms(mn,q.xi,q.mu,l,tr)))/(2*h);
chk('colloc gradient with data vs differences', abs(fd - g'*d)/abs(fd), 1e-5);
chk('colloc field scales (v3_elem vs v2 data)', rel(collocpinn.fieldScales(m.b),q.sc'), 1e-5);

    function chk(name, v, tol)
        ok = v <= tol;  nBad = nBad + ~ok;  r0 = {'FAIL','PASS'};
        fprintf('%s  %-46s %.3e (tol %.0e)\n', r0{ok+1}, name, v, tol);
    end
end
function v = vec(par)
q = pinn.fromWeights(par);  v = q.theta;
end
