function MU = sample(prm, N, seed, mode, margin, cs)
%% beamio.sample  Parameter samples mu = (r, phi, k, a) for T1.
%  mode 'lhs'    : Latin hypercube in the unit cube, mapped (phi and k log-uniform)
%  mode 'extrap' : LHS pool over the cube widened by margin (in normalised coordinates); samples with at least
%                  one coordinate outside [0,1] only; first N of a random order
%  mode 'random' : plain independent uniform draws (Monte Carlo)
rng(seed, 'twister'); if nargin < 6, cs = 'T1'; end
if nargin < 4, mode = 'lhs'; end
switch mode
    case 'lhs',    U = lhsdesign(N, 4);
    case 'random', U = rand(N, 4);
    case 'extrap'
        pool = lhsdesign(max(20*N, 1000), 4);
        pool = -margin + (1 + 2*margin)*pool;
        out = any(pool < 0 | pool > 1, 2);
        pool = pool(out, :);
        U = pool(randperm(size(pool, 1), N), :);
end
MU = beamio.unitToMu(prm, U, cs);
end
