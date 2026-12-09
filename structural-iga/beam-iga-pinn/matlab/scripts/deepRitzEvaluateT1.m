function rows = deepRitzEvaluateT1()
%% deepRitzEvaluateT1  Compare saved T1 DR, DR-BL, energy and weak runs.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
setupPaths();
maxNumCompThreads(1);
results = fullfile(fileparts(fileparts(here)),'results');
root = fullfile(results,'runs_matlab');
b = beampinn.problem('T1');
o = b.ops;
ops12 = iga.operators(o.p,o.breaks,12,o.form,true);
gates = b.prm.iga_pinn.gates;
methods = struct('dr','DR','drbl','DR-BL','energy','IGA energy','weak','IGA weak');
runs = dir(fullfile(root,'t1_*_s*'));
rows = {};
for i = 1:numel(runs)
    name = runs(i).name;
    tok = regexp(name,'^t1_(dr|drbl|energy|weak)_s(\d+)$','tokens','once');
    if ~runs(i).isdir || isempty(tok), continue; end
    modelFile = fullfile(root,name,'model.mat');
    if ~isfile(modelFile)
        fprintf('missing model.mat for %s\n',name);
        continue
    end
    q = load(modelFile,'net','p','rec');
    m = struct('b',b,'net',q.net,'p',q.p);
    test = deepritz.evaluate(m,'test',ops12);
    extrap = deepritz.evaluate(m,'extrap',ops12);
    pass = test.w.median < gates.G2_median && test.w.max < gates.G2_max;
    rows{end+1,1} = struct('name',name,'method',methods.(tok{1}),'seed',str2double(tok{2}), ...
        'seconds',q.rec.seconds,'best_val_median',q.rec.best_val_median, ...
        'g2_pass',pass,'test',test,'extrap',extrap); %#ok<AGROW>
end
assert(~isempty(rows),'deepritz:NoRuns','No completed T1 models in %s.',root);
for method = fieldnames(methods).'
    for seed = 0:2
        expected = sprintf('t1_%s_s%d',method{1},seed);
        if ~isfile(fullfile(root,expected,'model.mat'))
            fprintf('expected run missing: %s\n',expected);
        end
    end
end
printTable(rows,'test');
printTable(rows,'extrap');
path = fullfile(results,'T1_deepritz','metrics.json');
[fid,message] = fopen(path,'w','n','UTF-8');
assert(fid >= 0,'deepritz:OpenMetrics','Could not open %s: %s',path,message);
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(rows,'PrettyPrint',true));
fprintf('Wrote %s\n',path);
end

function printTable(rows,split)
fprintf('\nT1 %s (median unless marked otherwise)\n',split);
fprintf('%-14s %10s %10s %10s %10s %10s %10s %10s %10s %10s %10s %7s\n', ...
    'run','w','w p95','w max','theta','M','V','e_E1','e_E2','Pi 6/12','ms/sample','G2 test');
for i = 1:numel(rows)
    row = rows{i};
    a = row.(split);
    gate = '';
    if strcmp(split,'test')
        labels = {'FAIL','PASS'};
        gate = labels{1 + row.g2_pass};
    end
    fprintf('%-14s %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %7s\n', ...
        row.name,a.w.median,a.w.p95,a.w.max,a.th.median,a.M.median,a.V.median, ...
        a.e_E1.median,a.e_E2.median,a.quadrature_rel.median,a.inference_ms_per_sample,gate);
end
end
