function T4pinnEvaluate()
%% T4pinnEvaluate  test_N200 errors of the MATLAB-trained and the Python-trained nets
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));
c = twist.context();  d = weakform.discretize(c);  maxNumCompThreads(1);
t = load(fullfile(c.beam,'data','v3_elem','T4','test_N200.mat'));
Pref = twistpinn.packP(t);  out = fullfile(c.beam,'results','T4','matlab');
fx = load(fullfile(out,'python_fixture.mat'));
rows = [];
for src = {'matlab','python'}
    for md = {'weak','energy'}
        for seed = 0:2
            if strcmp(src{1},'matlab')
                q = load(fullfile(out, sprintf('%s_seed%d.mat',md{1},seed)));
                net = struct('sizes',q.sizes,'off',q.off,'theta',q.theta);  sec = q.rec.seconds;
            else
                tag = strrep(md{1},'energy','physics');
                net = pinn.fromWeights(fx.(sprintf('%s_%d',tag,seed)).par);  sec = NaN;
            end
            rows = [rows; evalOne(twistpinn.model(net,d), src{1}, md{1}, seed, sec, t, Pref)]; %#ok<AGROW>
        end
    end
end
fid = fopen(fullfile(out,'metrics.json'),'w');
fprintf(fid,'%s',jsonencode(rows,'PrettyPrint',true));  fclose(fid);
fprintf('%-7s %-7s %4s | mean %%: ux uy |u| along Estrain Knorm | max %%: ... | train s | infer ms\n','src','mode','seed');
for r = rows'
    fprintf('%-7s %-7s %4d |%s |%s | %6.1f | %.4f\n', r.src,r.mode,r.seed, ...
        sprintf(' %.4f',100*r.mean), sprintf(' %.4f',100*r.max), r.train_seconds, 1e3*r.inference_seconds);
end
for src = {'matlab','python'}
    for md = {'weak','energy'}
        s = rows(strcmp({rows.src},src{1}) & strcmp({rows.mode},md{1}));
        fprintf('3-seed mean %-7s %-7s: K-norm mean %.4f%%, max %.4f%%\n', src{1}, md{1}, ...
            100*mean(arrayfun(@(x) x.mean(6),s)), 100*mean(arrayfun(@(x) x.max(6),s)));
    end
end
end

function r = evalOne(m, src, mode, seed, sec, t, Pref)
d = m.d;  mu = t.mu;  P = twistpinn.predict(m, mu);
Q = qoi(d, mu, P);  Qr = qoi(d, mu, Pref);
den = abs(Qr);  den(:,1:2) = repmat(abs(Qr(:,3)),1,2);
E = [abs(Q - Qr)./den, twistpinn.energyError(d,mu,P,Pref)];
for k = 1:100, twistpinn.predict(m, mu(1,:)); end
t0 = tic;
for k = 1:3000, twistpinn.predict(m, mu(1,:)); end
inf1 = toc(t0)/3000;
r = struct('src',src,'mode',mode,'seed',seed,'mean',mean(E),'max',max(E), ...
    'train_seconds',sec,'inference_seconds',inf1);
end

function Q = qoi(d, mu, P)
% tip ux, uy (last u control point), |u|, along wind, strain energy
i = 3*(d.nU - 1);  x = P(:,i+1);  y = P(:,i+2);
W = 0.5*sum(weakform.applyK(d, weakform.fields(d,mu), P).*P, 2);
Q = [x, y, hypot(x,y), x.*cosd(mu(:,2)) + y.*sind(mu(:,2)), W];
end
