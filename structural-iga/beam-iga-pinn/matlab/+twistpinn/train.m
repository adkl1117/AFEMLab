function rec = train(mode, seed, opt)
%% twistpinn.train  Label-free IGA-PINN training (settings of train.py / train_weak.py)
arguments
    mode (1,:) char {mustBeMember(mode,{'weak','energy'})}
    seed (1,1) double
    opt.steps = 30000
    opt.batch = 128
    opt.lr = 1e-3
    opt.every = 3000
    opt.outdir = ''
end
c = twist.context();  d = weakform.discretize(c);
if isempty(opt.outdir), opt.outdir = fullfile(c.beam,'results','T4','matlab'); end
net = pinn.mlpInit([4 96 96 96 numel(d.active)], 0.005, RandStream('mt19937ar','Seed',seed));
m = twistpinn.model(net, d);
stream = RandStream('mt19937ar','Seed',17001 + seed);
% fixed validation points, recorded only (never in the loss or for selection)
vmu = twistpinn.sampleMu(128, RandStream('mt19937ar','Seed',93821));
vP  = weakform.solve(d, vmu);
st = [];  trace = [];  t0 = tic;
for step = 1:opt.steps
    lr = opt.lr*(0.05 + 0.95*0.5*(1 + cos(pi*(step - 1)/opt.steps)));
    [val, g] = twistpinn.loss(m, twistpinn.sampleMu(opt.batch, stream), mode);
    [m.net.theta, st] = pinn.adamStep(m.net.theta, g, st, lr);
    if step == 1 || mod(step,opt.every) == 0 || step == opt.steps
        e = twistpinn.energyError(d, vmu, twistpinn.predict(m, vmu), vP);
        trace = [trace; struct('step',step,'loss',val,'lr',lr, ...
            'val_energy_mean',mean(e),'val_energy_max',max(e))]; %#ok<AGROW>
        fprintf('%s seed %d step %5d loss %+.6e val %.4f%% / %.4f%%\n', mode,seed,step,val,100*mean(e),100*max(e));
    end
end
rec = struct('mode',mode,'seed',seed,'steps',opt.steps,'batch',opt.batch,'lr',opt.lr, ...
    'seconds',toc(t0),'threads',maxNumCompThreads,'trace',trace);
if ~isfolder(opt.outdir), mkdir(opt.outdir); end
theta = m.net.theta;  sizes = m.net.sizes;  off = m.net.off;
base = fullfile(opt.outdir, sprintf('%s_seed%d',mode,seed));
save([base '.mat'],'theta','sizes','off','rec','-v7');
fid = fopen([base '.json'],'w');  fprintf(fid,'%s',jsonencode(rec,'PrettyPrint',true));  fclose(fid);
end
