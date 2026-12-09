function pinnEvaluateAll()
%% pinnEvaluateAll  test / extrap errors of the formal T1/T2 MATLAB runs that exist
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  setupPaths();
root = fullfile(fileparts(beamio.dataDir('v3_elem')),'..','results','runs_matlab');
rows = [];
for cs = {'T1','T2'}
    b = beampinn.problem(cs{1});
    for md = {'energy','weak'}
        for s = 0:2
            name = sprintf('%s_%s_s%d', lower(cs{1}), md{1}, s);
            f = fullfile(root,name,'model.mat');
            if ~isfile(f), fprintf('missing %s\n', name);  continue; end
            q = load(f);  m = struct('b',b,'net',q.net,'p',q.p);
            r = struct('name',name,'seconds',q.rec.seconds,'last_step',q.rec.trace(end).step, ...
                'best_val_median',q.rec.best_val_median, ...
                'test',beampinn.evaluate(m,'test'),'extrap',beampinn.evaluate(m,'extrap'));
            if strcmp(cs{1},'T2'), c = sprintf(' | contact p95 %.2e', r.test.contact_len_abs.p95); else, c = ''; end
            fprintf('%-13s w med %.2e p95 %.2e max %.2e | V med %.2e | Enorm med %.2e%s | extrap w med %.2e | %d steps %.0f s\n', ...
                name, r.test.w.median, r.test.w.p95, r.test.w.max, r.test.V.median, r.test.energy_norm.median, c, ...
                r.extrap.w.median, r.last_step, r.seconds);
            rows = [rows; {r}]; %#ok<AGROW>
        end
    end
end
fid = fopen(fullfile(root,'metrics.json'),'w');  fprintf(fid,'%s',jsonencode(rows,'PrettyPrint',true));  fclose(fid);
end
