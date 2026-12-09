function coef = fieldScales(b)
%% collocpinn.fieldScales  Log-linear fits of the RMS of w, th, M, V (ampfit set), 5 x 4
ds = beampinn.dataset('T1','ampfit');  o = b.ops;  f = beampinn.fields(b, ds.MU);
Pw = ds.P(:,1:o.nw);  Pt = ds.P(:,o.nw+1:end);  th = Pt*o.C0';
F = {Pw*o.B0', th, -f.e.*(Pt*o.C1'), f.a./f.phi.*(Pw*o.B1' - th)};
Y = cell2mat(cellfun(@(y) log(sqrt(y.^2*o.wq)), F, 'UniformOutput', false));
coef = beampinn.ampFeatures(ds.MU)\Y;
end
