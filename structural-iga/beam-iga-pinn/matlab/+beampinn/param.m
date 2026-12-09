function p = param(b, scheme, amp)
%% beampinn.param  Output map Pfree = s(mu) Q0 D(mu)^(-1/2) z
% 'E' foundation-aware basis, 'A' eigenbasis of Kbar, 'Achi'/'Echi' the same with
% the mean contact indicator of the ampfit set (T2).
pb = timo.precond_basis(b.ops, b.prm.iga_pinn.mu_ref.(b.cs)(:)', b.T, b.free, b.cs);
p.scheme = scheme;  p.amp = amp;  p.kbar = pb.kbar;  p.coef = [];
if strcmp(amp,'fit')
    here = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    j = jsondecode(fileread(fullfile(here,'results',['amp_fit_' b.cs '.json'])));
    p.coef = j.coef.(scheme);
end
M = pb.Mbar;  kb = pb.kbar;
if endsWith(scheme,'chi')
    ds = beampinn.dataset(b.cs,'ampfit');  o = b.ops;
    M = zeros(o.ndof);
    M(1:o.nw,1:o.nw) = o.B0'*((o.wq.*mean(ds.chi,1)').*o.B0);
    M = M(b.free,b.free);
    if strcmp(scheme,'Achi'), kb = 1e3; end
end
Kbar = pb.Kbar0 + kb*M;  Kbar = (Kbar + Kbar')/2;  n = size(Kbar,1);
switch scheme
    case 'E',            p.Q0 = pb.Phi;  p.nu = pb.nu(:);
    case {'A','Achi'},   [V,L] = eig(Kbar,'vector');  p.Q0 = V./sqrt(L)';  p.nu = zeros(n,1);
    case 'Echi'
        Li = inv(chol(Kbar,'lower'));  S = Li*M*Li';
        [U,L] = eig((S + S')/2,'vector');  p.Q0 = Li'*U;  p.nu = max(L,0);
    otherwise, error('unknown scheme %s', scheme);
end
p.Q0inv = p.Q0'*Kbar;
end
