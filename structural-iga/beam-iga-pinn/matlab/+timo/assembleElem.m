function [K, f] = assembleElem(g, fl, chi, part)
%% timo.assembleElem  Element-wise assembly (adapted from solveStraightTimoshenkoBeam.m, section 4).
%  Loop over elements and Gauss points; local B-matrices (rows of the strain operators) exactly as in the 3D beam code,
%  reduced to the planar case with the Winkler term:
%      Bk = theta'                (curvature),     Bg = w' - theta   (shear),     Bw = w   (foundation)
%      Ke = e Bk'Bk + (a/phi) Bg'Bg + k chi Bw'Bw,      K(loc,loc) += Ke * w_q,      f(iU) += N_U q w_q
%  DOF layout [P_w (nU); P_theta (nR)] (the 3D code interleaves its components; this project keeps the block layout).
%  part: 'all' (default), 'elastic' (no foundation, + load vector), 'contact' (foundation term only, f = []).
%  K is returned full.
if nargin < 3 || isempty(chi), chi = 1; end
if nargin < 4, part = 'all'; end
nlu = g.p + 1; nlr = g.pt + 1; nLoc = nlu + nlr; nw = g.nU; n = nw + g.nR;
cU = 1:nlu; cR = 1:nlr;
doEl = ~strcmp(part, 'contact'); doCo = ~strcmp(part, 'elastic');
I = zeros(g.G*nLoc^2, 1); J = I; V = I; ptr = 0;
f = zeros(n, 1);
blkI = repmat((1:nLoc)', 1, nLoc); blkJ = blkI';
for e = 1:g.nel
    for q = 1:g.ng
        gi = (e - 1)*g.ng + q;
        loc = [g.iU(gi, :), nw + g.iR(gi, :)];
        Ke = zeros(nLoc);
        if doEl
            Bk = zeros(1, nLoc); Bk(nlu + cR) = g.NRx(gi, :);
            Bg = zeros(1, nLoc); Bg(cU) = g.NUx(gi, :); Bg(nlu + cR) = -g.NR(gi, :);
            Ke = Ke + fl.e(gi)*(Bk'*Bk) + (fl.a(gi)/fl.phi)*(Bg'*Bg);
            f(g.iU(gi, :)) = f(g.iU(gi, :)) + g.NU(gi, :)'*fl.q(gi)*g.w(gi);
        end
        if doCo
            ch = chi(min(gi, numel(chi)));
            if ch ~= 0
                Bw = zeros(1, nLoc); Bw(cU) = g.NU(gi, :);
                Ke = Ke + fl.k*ch*(Bw'*Bw);
            end
        end
        idx = ptr + (1:nLoc^2);
        I(idx) = loc(blkI(:)); J(idx) = loc(blkJ(:)); V(idx) = Ke(:)*g.w(gi);
        ptr = ptr + nLoc^2;
    end
end
K = full(sparse(I, J, V, n, n));
if strcmp(part, 'contact'), f = []; end
end
