function [T, free_idx1] = bc(ops, kind)
%% timo.bc  Embedding matrix T (all control points = T * free variables) and free_idx1.
%  DOF layout: [P_w (nw); P_theta (nt)].  Open knot vectors interpolate the end values, so
%  fixing the first/last control point fixes the end value.
%   'T1'         clamped at xi=0 (w, theta), pinned at xi=1 (w)
%   'T2'         free-free, no constraint (the tensionless foundation restrains the rigid modes)
%   'cantilever' clamped at xi=0, free at xi=1
%   'simply'     pinned at both ends (w = 0)
nw = ops.nw; n = ops.nw + ops.nt;
switch kind
    case 'T1',         fixed = [1, nw + 1, nw];
    case 'T2',         fixed = [];
    case 'cantilever', fixed = [1, nw + 1];
    case 'simply',     fixed = [1, nw];
    otherwise, error('unknown bc %s', kind);
end
free_idx1 = setdiff(1:n, fixed);
T = zeros(n, numel(free_idx1));
T(sub2ind(size(T), free_idx1, 1:numel(free_idx1))) = 1;
end
