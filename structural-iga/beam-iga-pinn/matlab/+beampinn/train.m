function [m, rec] = train(name, cs, seed, opt)
%% beampinn.train  IGA-PINN training for T1/T2 (port of iga_pinn/train.py)
% modes energy | weak | hybrid | data; Adam (cosine) then L-BFGS on a fixed batch;
% the weights with the best validation median of w are kept (as in Python).
% L-BFGS is fminunc's, so its line search differs from PyTorch's strong Wolfe.
arguments
    name char
    cs char {mustBeMember(cs,{'T1','T2'})}
    seed (1,1) double
    opt.scheme = 'E'
    opt.amp = 'fit'
    opt.mode = 'energy'
    opt.N = 0
    opt.beta = 1
    opt.smooth = false
    opt.adamSteps = []
    opt.lbfgsIters = []
    opt.every = 500
end
b = beampinn.problem(cs);  cfg = b.prm.iga_pinn;
if isempty(opt.adamSteps), opt.adamSteps = cfg.adam.steps; end
if isempty(opt.lbfgsIters), opt.lbfgsIters = cfg.lbfgs.iters; end
val = beampinn.dataset(cs,'val');  tr = [];
if ismember(opt.mode,{'hybrid','data'}), tr = beampinn.dataset(cs, sprintf('train_N%d',opt.N)); end
m.b = b;  m.p = beampinn.param(b, opt.scheme, opt.amp);
sz = [4 repmat(cfg.net.width,1,cfg.net.depth) numel(b.free)];
m.net = pinn.mlpInit(sz, cfg.net.last_layer_init_std, RandStream('mt19937ar','Seed',seed));
rng(seed,'twister');  sob = scramble(sobolset(4),'MatousekAffineOwen');  pos = 0;
taus = {[]};  if opt.smooth, taus = {0.1,1e-2,1e-3,1e-4,[]}; end
lr0 = cfg.adam.lr;  lr1 = cfg.adam.lr_min;  nS = opt.adamSteps;  st = [];
best = struct('med',inf,'theta',m.net.theta);  trace = [];  t0 = tic;
for it = 0:nS
    tf = taus{min(floor(it/max(floor(nS/numel(taus)),1)) + 1, numel(taus))};
    lr = lr1 + 0.5*(lr0 - lr1)*(1 + cos(pi*it/max(nS,1)));
    [v, g] = beampinn.loss(m, draw(cfg.adam.batch), opt.mode, tr=tr, beta=opt.beta, tauFactor=tf);
    [m.net.theta, st] = pinn.adamStep(m.net.theta, g, st, lr);
    if mod(it,opt.every) == 0, record(it, v, 'adam', m.net.theta); end
end
if opt.lbfgsIters > 0 && ~strcmp(opt.mode,'data')
    mu = draw(cfg.lbfgs.fixed_batch);
    o = optimoptions('fminunc','Algorithm','quasi-newton','HessianApproximation',{'lbfgs',50}, ...
        'SpecifyObjectiveGradient',true,'MaxIterations',opt.lbfgsIters,'MaxFunctionEvaluations',1e7, ...
        'OptimalityTolerance',1e-14,'StepTolerance',1e-18,'Display','off','OutputFcn',@onIter);
    fminunc(@obj, best.theta, o);
end
m.net.theta = best.theta;
rec = struct('name',name,'cs',cs,'seed',seed,'opt',opt,'seconds',toc(t0), ...
    'best_val_median',best.med,'threads',maxNumCompThreads,'trace',trace);
out = fullfile(fileparts(beamio.dataDir('v3_elem')),'..','results','runs_matlab',name);
if ~isfolder(out), mkdir(out); end
net = m.net;  p = m.p;
save(fullfile(out,'model.mat'),'net','p','rec','-v7');
fid = fopen(fullfile(out,'history.json'),'w');  fprintf(fid,'%s',jsonencode(rec,'PrettyPrint',true));  fclose(fid);

    function mu = draw(n)
        mu = beamio.unitToMu(b.prm, sob(pos+(1:n),:), cs);  pos = pos + n;
    end
    function [v, g] = obj(th)
        q = m;  q.net.theta = th;
        [v, g] = beampinn.loss(q, mu, opt.mode, tr=tr, beta=opt.beta);
    end
    function stop = onIter(th, ov, state)
        stop = false;
        if strcmp(state,'iter') && ov.iteration > 0 && mod(ov.iteration,100) == 0
            record(nS + ov.iteration, ov.fval, 'lbfgs', th);
        end
        if strcmp(state,'done'), record(nS + ov.iteration, ov.fval, 'lbfgs', th); end
    end
    function record(step, v, phase, th)
        q = m;  q.net.theta = th;
        e = beampinn.errors(b, val.MU, beampinn.predict(q, val.MU), val.P);  md = median(e.w);
        if md < best.med, best.med = md;  best.theta = th; end
        trace = [trace; struct('step',step,'loss',v,'val_median',md,'val_max',max(e.w),'phase',phase,'time',toc(t0))];
        if mod(step,10*opt.every) == 0 || strcmp(phase,'lbfgs')
            fprintf('[%s] %s %6d loss %+.5e val w median %.2e max %.2e (%.0fs)\n',name,phase,step,v,md,max(e.w),toc(t0));
        end
    end
end
