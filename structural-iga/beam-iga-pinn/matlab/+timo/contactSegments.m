function [xa, xb, nseg, L, segs] = contactSegments(x, w)
%% timo.contactSegments  Segments where w > 0 on a grid, end points by linear interpolation of the zero crossings.
x = x(:); w = w(:);
pos = w > 0;
d = diff([0; pos; 0]);
i0 = find(d == 1); i1 = find(d == -1) - 1;    % first/last positive index of each segment
nseg = numel(i0);
segs = zeros(nseg, 2);
for s = 1:nseg
    a = i0(s); b = i1(s);
    if a == 1, segs(s, 1) = x(1); else, segs(s, 1) = x(a-1) + (x(a) - x(a-1))*(-w(a-1))/(w(a) - w(a-1)); end
    if b == numel(x), segs(s, 2) = x(end); else, segs(s, 2) = x(b) + (x(b+1) - x(b))*w(b)/(w(b) - w(b+1)); end
end
if nseg == 0, xa = NaN; xb = NaN; L = 0; else, xa = segs(1, 1); xb = segs(end, 2); L = sum(segs(:, 2) - segs(:, 1)); end
end
