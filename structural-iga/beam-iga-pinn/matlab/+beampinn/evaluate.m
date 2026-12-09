function r = evaluate(m, split)
%% beampinn.evaluate  median / p95 / max of the field errors on 'test' or 'extrap'
ds = beampinn.dataset(m.b.cs, split);  P = beampinn.predict(m, ds.MU);
[e, contact] = beampinn.errors(m.b, ds.MU, P, ds.P);
e.energy_norm = beampinn.energyNormError(m.b, ds.MU, P, ds.P);
if strcmp(m.b.cs,'T2'), e.contact_len_abs = contact; end
for k = fieldnames(e)'
    v = e.(k{1});
    r.(k{1}) = struct('median',median(v),'p95',pct(v),'max',max(v));
end
end
function q = pct(v)                 % linear-interpolation percentile (numpy default)
v = sort(v);  x = 1 + 0.95*(numel(v) - 1);  i = floor(x);
q = v(i) + (x - i)*(v(min(i+1,end)) - v(i));
end
