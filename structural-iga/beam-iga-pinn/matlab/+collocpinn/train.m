function [m, rec] = train(name, seed, opt)
%% collocpinn.train  Collocation PINN for T1 (port of colloc_pinn.py)
arguments
    name char
    seed (1,1) double
    opt.N = 0
    opt.steps = 20000
    opt.nx = 64
    opt.nmu = 64
    opt.width = 128
    opt.depth = 5
    opt.lr = 1e-3
    opt.limitMin = 60
end
m.b = beampinn.problem('T1');  m.sc = collocpinn.fieldScales(m.b);
m.net = pinn.mlpInit([5 repmat(opt.width,1,opt.depth) 4], [], RandStream('mt19937ar','Seed',seed));
rng(seed,'twister');  sob = scramble(sobolset(5),'MatousekAffineOwen');
val = beampinn.dataset('T1','val');  tr = [];
if opt.N > 0, tr = beampinn.dataset('T1',sprintf('train_N%d',opt.N)); end
o = m.b.ops;  wr = val.P(:,1:o.nw)*o.B0';
lam = ones(1,5);  nT = 4 + ~isempty(tr);  st = [];  trace = [];  best = inf;  bt = m.net.theta;  t0 = tic;
for it = 0:opt.steps
    u = sob(it*opt.nmu + (1:opt.nmu),:);
    mu = beamio.unitToMu(m.b.prm, u(:,1:4), 'T1');  xi = sort(rand(opt.nmu,opt.nx),2);
    if it > 0 && mod(it,100) == 0
        gn = zeros(1,nT);
        for j = 1:nT, [~,gj] = collocpinn.terms(m,xi,mu,lam,tr,j);  gn(j) = norm(gj); end
        lam(1:nT) = 0.9*lam(1:nT) + 0.1*max(gn)./(gn + 1e-12);
    end
    [v, g] = collocpinn.terms(m, xi, mu, lam, tr, []);
    lr = 1e-5 + 0.5*(opt.lr - 1e-5)*(1 + cos(pi*it/max(opt.steps,1)));
    [m.net.theta, st] = pinn.adamStep(m.net.theta, g, st, lr);
    if mod(it,500) == 0
        F = collocpinn.fields(m, o.xi_g', val.MU, false);  w = F(:,:,1);
        md = median(sqrt(((w - wr).^2*o.wq)./(wr.^2*o.wq)));
        if md < best, best = md;  bt = m.net.theta; end
        trace = [trace; struct('step',it,'loss',sum(lam.*v),'val_median',md)]; %#ok<AGROW>
        if mod(it,2500) == 0, fprintf('[%s] step %d loss %.3e val w median %.3e (%.0fs)\n',name,it,sum(lam.*v),md,toc(t0)); end
    end
    if toc(t0)/60 > opt.limitMin, break; end
end
m.net.theta = bt;
rec = struct('name',name,'seed',seed,'opt',opt,'seconds',toc(t0),'best_val_median',best,'trace',trace);
out = fullfile(fileparts(beamio.dataDir('v3_elem')),'..','results','runs_matlab',name);
if ~isfolder(out), mkdir(out); end
net = m.net;  sc = m.sc;
save(fullfile(out,'model.mat'),'net','sc','rec','-v7');
end
