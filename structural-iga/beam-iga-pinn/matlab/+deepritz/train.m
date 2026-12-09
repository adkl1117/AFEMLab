function [m, rec] = train(features, seed, opt)
%% train  Sequential T1 Deep Ritz optimization with validation-based selection.
arguments
    features (1,:) char {mustBeMember(features,{'none','bl'})}
    seed (1,1) double {mustBeInteger,mustBeNonnegative}
    opt.adamSteps (1,1) double {mustBeInteger,mustBeNonnegative} = 30000
    opt.lbfgsIters (1,1) double {mustBeInteger,mustBeNonnegative} = 1000
    opt.batch (1,1) double {mustBeInteger,mustBePositive} = 64
    opt.fixedBatch (1,1) double {mustBeInteger,mustBePositive} = 512
    opt.gradBlock (1,1) double {mustBeInteger,mustBePositive} = 64
    opt.every (1,1) double {mustBeInteger,mustBePositive} = 500
    opt.saveRun (1,1) logical = true
end
maxNumCompThreads(1);
[name, out] = deepritz.runLocation(features,seed);
modelFile = fullfile(out,'model.mat');
b = beampinn.problem('T1');
if opt.saveRun && isfile(modelFile)
    fprintf('skip %s (model.mat exists)\n',name);
    saved = load(modelFile,'net','p','rec');
    m = struct('b',b,'net',saved.net,'p',saved.p);
    rec = saved.rec;
    return
end

m = deepritz.init(b,features,seed);
val = beampinn.dataset('T1','val');
wRef = val.P(:,1:b.ops.nw)*b.ops.B0.';
valNorm = (wRef.^2)*b.ops.wq;
cfg = b.prm.iga_pinn.adam;
nS = opt.adamSteps;
rng(seed,'twister');
sob = scramble(sobolset(4),'MatousekAffineOwen');
pos = 0;
st = [];
trace = struct('step',{},'loss',{},'val_median',{},'val_max',{},'phase',{},'time',{});
best = struct('med',inf,'theta',m.net.theta,'step',0,'phase','initial');
logID = -1;
if opt.saveRun
    if ~isfolder(out), mkdir(out); end
    logID = openOutput(fullfile(out,'train.log'));
    closeLog = onCleanup(@() fclose(logID)); %#ok<NASGU>
end
t0 = tic;
logLine('[%s] features=%s seed=%d Adam=%d batch=%d L-BFGS=%d fixed batch=%d AD block=%d threads=%d\n', ...
    name,features,seed,nS,opt.batch,opt.lbfgsIters,opt.fixedBatch,opt.gradBlock,maxNumCompThreads);

record(0,deepritz.loss(m,val.MU,opt.gradBlock),'initial',m.net.theta);
for step = 1:nS
    progress = (step - 1)/max(nS - 1,1);
    lr = cfg.lr_min + 0.5*(cfg.lr - cfg.lr_min)*(1 + cos(pi*progress));
    batchMU = draw(opt.batch);
    [v,g] = deepritz.loss(m,batchMU,opt.gradBlock);
    assert(isfinite(v) && all(isfinite(g)),'deepritz:NonfiniteAdam', ...
        'Nonfinite Adam objective or gradient at step %d.',step);
    [m.net.theta,st] = pinn.adamStep(m.net.theta,g,st,lr);
    if mod(step,opt.every) == 0 || step == nS
        % Report the objective at the same weights that are checked on val.
        record(step,deepritz.loss(m,batchMU,opt.gradBlock),'adam',m.net.theta);
    end
end

if opt.lbfgsIters > 0
    fixedMU = draw(opt.fixedBatch);
    options = optimoptions('fminunc','Algorithm','quasi-newton', ...
        'HessianApproximation',{'lbfgs',50},'SpecifyObjectiveGradient',true, ...
        'MaxIterations',opt.lbfgsIters,'MaxFunctionEvaluations',1e7, ...
        'OptimalityTolerance',1e-14,'StepTolerance',1e-18, ...
        'Display','off','OutputFcn',@onIter);
    [~,~,flag,info] = fminunc(@objective,best.theta,options);
    logLine('[%s] L-BFGS exit flag %d after %d iterations (%d objective calls)\n', ...
        name,flag,info.iterations,info.funcCount);
end

m.net.theta = best.theta;
rec = struct('name',name,'cs','T1','seed',seed,'features',features,'opt',opt, ...
    'seconds',toc(t0),'best_val_median',best.med,'best_step',best.step, ...
    'best_phase',best.phase,'threads',maxNumCompThreads,'trace',trace);
logLine('[%s] selected %s step %d, val w median %.3e (%.1fs)\n', ...
    name,best.phase,best.step,best.med,rec.seconds);
if opt.saveRun
    writeHistory(fullfile(out,'history.json'),rec);
    net = m.net;
    p = m.p;
    tempModel = [tempname(out) '.mat'];
    save(tempModel,'net','p','rec','-v7');
    [ok,message] = movefile(tempModel,modelFile);
    assert(ok,'deepritz:SaveModel','Could not save %s: %s',modelFile,message);
end

    function mu = draw(n)
        mu = beamio.unitToMu(b.prm,sob(pos+(1:n),:),'T1');
        pos = pos + n;
    end

    function [v,g] = objective(theta)
        q = m;
        q.net.theta = theta;
        [v,g] = deepritz.loss(q,fixedMU,opt.gradBlock);
    end

    function stop = onIter(theta,optimValues,state)
        stop = false;
        k = optimValues.iteration;
        checkpoint = strcmp(state,'iter') && k > 0 && mod(k,opt.every) == 0;
        final = strcmp(state,'done') && trace(end).step ~= nS + k;
        if checkpoint || final
            record(nS + k,optimValues.fval,'lbfgs',theta);
        end
    end

    function record(step,v,phase,theta)
        q = m;
        q.net.theta = theta;
        u = deepritz.field(q,val.MU,b.ops.xi_g,false);
        e = sqrt(((u.w - wRef).^2*b.ops.wq)./valNorm);
        assert(isfinite(v) && all(isfinite(e)),'deepritz:NonfiniteCheckpoint', ...
            'Nonfinite loss or validation error at %s step %d.',phase,step);
        md = median(e);
        if md < best.med
            best = struct('med',md,'theta',theta,'step',step,'phase',phase);
        end
        trace(end+1) = struct('step',step,'loss',v,'val_median',md, ...
            'val_max',max(e),'phase',phase,'time',toc(t0));
        logLine('[%s] %s %6d loss %+.5e val w median %.3e max %.3e (%.1fs)\n', ...
            name,phase,step,v,md,max(e),trace(end).time);
    end

    function logLine(fmt,varargin)
        fprintf(fmt,varargin{:});
        if logID >= 0, fprintf(logID,fmt,varargin{:}); end
    end
end

function fid = openOutput(path)
[fid,message] = fopen(path,'w','n','UTF-8');
assert(fid >= 0,'deepritz:OpenOutput','Could not open %s: %s',path,message);
end

function writeHistory(path,rec)
fid = openOutput(path);
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(rec,'PrettyPrint',true));
end
