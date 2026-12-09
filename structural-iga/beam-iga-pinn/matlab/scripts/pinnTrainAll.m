function pinnTrainAll(cs, modes, seeds)
%% pinnTrainAll  Formal T1/T2 IGA-PINN runs, settings of the Python main runs
% T1: scheme E, T2: scheme Achi; amp fit; 30000 Adam + up to 1000 L-BFGS (params.json).
% Single thread. Finished runs (model.mat present) are skipped.
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  setupPaths();
maxNumCompThreads(1);
scheme = struct('T1','E','T2','Achi');
for md = modes
    for s = seeds
        name = sprintf('%s_%s_s%d', lower(cs), md{1}, s);
        done = fullfile(fileparts(beamio.dataDir('v3_elem')),'..','results','runs_matlab',name,'model.mat');
        if isfile(done), fprintf('skip %s\n', name);  continue; end
        beampinn.train(name, cs, s, scheme=scheme.(cs), amp='fit', mode=md{1});
    end
end
end
