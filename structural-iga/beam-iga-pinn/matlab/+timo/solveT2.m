function sol = solveT2(ops, sec, opt)
%% timo.solveT2  Tensionless Winkler foundation, free-free beam: primal active-set iteration (plan v3 5.4).
%  chi (Gauss points) starts at 1 (first iterate = bilateral solution P_bil), is updated by chi = (w_g > 0)
%  until it stops changing.  Cycles (hash of visited chi) and non-SPD matrices give conv = 0.
%  opt.chi0 : start pattern (default ones);  opt.force_chi : if given, solve once with that chi (no iteration);
%  opt.maxit (default params solver.active_set_max_iter = 50);  opt.damp : flip at most half of the changing points.
if nargin < 3, opt = struct(); end
maxit = 50; if isfield(opt, 'maxit'), maxit = opt.maxit; end
ng = numel(ops.wq);
if ~isfield(ops, 'S')   % sparse copies, cached by the caller via timo.prepT2 (fallback here)
    ops = timo.prepT2(ops);
end
fl = timo.fields(ops, sec);
nw = ops.nw;
elem = timo.useElem(ops);
if elem          % element-wise assembly (solveStraightTimoshenkoBeam.m): elastic part once, foundation part per iteration
    gr = ops.grid; [Kel, f] = timo.assembleElem(gr, fl, [], 'elastic');
else
    W = ops.wq; s = W.*fl.a/fl.phi;
    Kww0 = ops.S.B1'*(s.*ops.S.B1);
    Kwt = -ops.S.B1'*(s.*ops.S.C0);
    Ktt = ops.S.C1'*((W.*fl.e).*ops.S.C1) + ops.S.C0'*(s.*ops.S.C0);
    f = [ops.S.B0'*(W.*fl.q); zeros(ops.nt, 1)];
end
chi = ones(ng, 1); if isfield(opt, 'chi0'), chi = double(opt.chi0(:)); end
seen = containers.Map('KeyType', 'char', 'ValueType', 'double');
conv = 0; iters = 0; P_bil = []; spd = true; cyc = false;
single = isfield(opt, 'force_chi');
if single, chi = double(opt.force_chi(:)); maxit = 1; end
for it = 1:maxit
    iters = it;
    if elem
        K = Kel + timo.assembleElem(gr, fl, chi, 'contact');
    else
        Kww = Kww0 + ops.S.B0'*((W.*fl.k.*chi).*ops.S.B0);
        K = [Kww, Kwt; Kwt', Ktt]; K = (K + K')/2;
    end
    [R, flag] = chol(K);
    if flag ~= 0, spd = false; break; end
    P = R\(R'\f);
    if it == 1 && ~single, P_bil = P; end
    if single, conv = 1; break; end
    if elem, w = sum(gr.NU.*reshape(P(gr.iU), size(gr.iU)), 2); else, w = ops.S.B0*P(1:nw); end
    chin = double(w > 0);
    if isfield(opt, 'damp') && opt.damp
        d = find(chin ~= chi);
        if numel(d) > 2, [~, o] = sort(abs(w(d)), 'descend'); d = d(o(1:ceil(numel(d)/2))); chin = chi; chin(d) = 1 - chi(d); end
    end
    if isequal(chin, chi), conv = 1; break; end
    key = char(chin' + '0');   % exact pattern string
    if isKey(seen, key), cyc = true; break; end
    seen(key) = it; chi = chin;
end
if isempty(P_bil), P_bil = P; end
sol.P = P; sol.Pfree = P; sol.chi = chi; sol.iters = iters; sol.conv = conv && spd && all(isfinite(P));
sol.cycle = cyc; sol.spd = spd; sol.P_bil = P_bil;
sol.K = K; sol.f = f; sol.sec = sec;
sol.strainEnergy = 0.5*(P'*K*P);
end
