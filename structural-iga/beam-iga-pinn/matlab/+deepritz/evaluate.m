function r = evaluate(m, split, ops12)
%% evaluate  Field, energy and quadrature errors on test or extrap.
% Deep Ritz model files carry p.features. Older IGA-PINN models carry p.Q0.
b = m.b;
o = b.ops;
if nargin < 3, ops12 = iga.operators(o.p,o.breaks,12,o.form,true); end
ds = beampinn.dataset('T1',split);
isDeepRitz = isfield(m.p,'features');
% Warm the inference path at an independent reference parameter.
muRef = b.prm.iga_pinn.mu_ref.T1(:).';
infer(m,muRef,o,isDeepRitz);

t = tic;
[u,f,P] = infer(m,ds.MU,o,isDeepRitz);
seconds = toc(t);
ref = deepritz.igaField(o,ds.P);
Pi = deepritz.energy(u,f,o.wq);
if isDeepRitz
    ref = resultants(ref,f);
    for field = {'w','th','M','V'}
        k = field{1};
        r.(k) = stats(sqrt(((u.(k) - ref.(k)).^2*o.wq)./(ref.(k).^2*o.wq)));
    end
    PiRef = deepritz.energy(ref,f,o.wq);
    r.e_E1 = stats(sqrt(max(Pi - PiRef,0)./(-PiRef)));
    u12 = predictDR(m,ds.MU,ops12.xi_g);
else
    legacy = beampinn.evaluate(m,split);
    r = rmfield(legacy,'energy_norm');
    r.e_E1 = legacy.energy_norm;
    u12 = deepritz.igaField(ops12,P);
end

for field = {'w','th','dw','dth'}
    k = field{1};
    du.(k) = u.(k) - ref.(k);
end
errEnergy = deepritz.energyDensity(du,f)*o.wq;
refEnergy = deepritz.energyDensity(ref,f)*o.wq;
r.e_E2 = stats(sqrt(errEnergy./refEnergy));

f12 = beampinn.fields(b,ds.MU,ops12.xi_g);
Pi12 = deepritz.energy(u12,f12,ops12.wq);
r.quadrature_rel = stats(abs(Pi12 - Pi)./max(abs(Pi),realmin));
r.inference_seconds = seconds;
r.inference_ms_per_sample = 1000*seconds/size(ds.MU,1);
r.n_samples = size(ds.MU,1);
end

function [u,f,P] = infer(m,mu,ops,isDeepRitz)
f = beampinn.fields(m.b,mu,ops.xi_g);
P = [];
if isDeepRitz
    u = predictDR(m,mu,ops.xi_g);
else
    P = beampinn.predict(m,mu);
    u = deepritz.igaField(ops,P);
end
u = resultants(u,f);
end

function u = resultants(u,f)
u.M = -f.e.*u.dth;
u.V = (f.a./f.phi).*(u.dw - u.th);
end

function u = predictDR(m,mu,x)
B = size(mu,1);
blockSize = 64;
blank = zeros(B,numel(x));
u = struct('w',blank,'th',blank,'dw',blank,'dth',blank);
for first = 1:blockSize:B
    ids = first:min(first + blockSize - 1,B);
    block = deepritz.field(m,mu(ids,:),x);
    u.w(ids,:) = block.w;
    u.th(ids,:) = block.th;
    u.dw(ids,:) = block.dw;
    u.dth(ids,:) = block.dth;
end
end

function s = stats(v)
assert(all(isfinite(v)),'deepritz:NonfiniteMetric','Evaluation produced a nonfinite metric.');
v = sort(v(:));
x = 1 + 0.95*(numel(v) - 1);
i = floor(x);
p95 = v(i) + (x - i)*(v(min(i+1,numel(v))) - v(i));
s = struct('median',median(v),'p95',p95,'max',v(end));
end
