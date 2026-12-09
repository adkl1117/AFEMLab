function R = paramRanges(prm, cs)
%% beamio.paramRanges  4x2 matrix [lo hi] of the case parameters (jsondecode gives cells for mixed arrays).
if nargin < 2, cs = 'T1'; end
P = prm.parameters.(cs);
f = @(c) [double(c{1}), double(c{2})];
n = P.names;
R = zeros(4, 2);
for i = 1:4, R(i, :) = f(P.(n{i})); end
end
