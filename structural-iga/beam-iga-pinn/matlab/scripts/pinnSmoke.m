%% pinnSmoke  Short runs of the T1/T2 training entry points (not converged results)
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  setupPaths();
maxNumCompThreads(1);
runs = {'T1','E','energy',false; 'T1','E','weak',false; 'T1','E','hybrid',false; 'T1','E','data',false
        'T2','Achi','energy',false; 'T2','Achi','weak',false; 'T2','E','energy',true};
for i = 1:size(runs,1)
    name = sprintf('smoke_%s_%s_%s%d', runs{i,:});
    [m, rec] = beampinn.train(name, runs{i,1}, 0, scheme=runs{i,2}, mode=runs{i,3}, smooth=runs{i,4}, ...
        N=50, adamSteps=300, lbfgsIters=20, every=100);
    r = beampinn.evaluate(m,'test');
    fprintf('%s: val median %.2e -> %.2e, test w median %.2e, %.1f s\n', name, rec.trace(1).val_median, ...
        rec.best_val_median, r.w.median, rec.seconds);
    assert(rec.best_val_median < rec.trace(1).val_median);
end
[~, rec] = collocpinn.train('smoke_colloc', 0, N=20, steps=500);
fprintf('colloc: val median %.2e -> %.2e, %.1f s\n', rec.trace(1).val_median, rec.best_val_median, rec.seconds);
disp('pinnSmoke PASS');
