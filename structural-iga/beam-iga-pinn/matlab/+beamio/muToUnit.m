function U = muToUnit(prm, MU, cs)
if nargin < 3, cs = 'T1'; end
R = beamio.paramRanges(prm, cs);
U = zeros(size(MU));
U(:, 1) = (MU(:, 1) - R(1, 1))/(R(1, 2) - R(1, 1));
U(:, 2) = (log10(MU(:, 2)) - log10(R(2, 1)))/(log10(R(2, 2)) - log10(R(2, 1)));
U(:, 3) = (log10(MU(:, 3)) - log10(R(3, 1)))/(log10(R(3, 2)) - log10(R(3, 1)));
U(:, 4) = (MU(:, 4) - R(4, 1))/(R(4, 2) - R(4, 1));
end
