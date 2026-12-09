function q = qoiFromFields(x, w, M, V, k, strainEnergy)
%% timo.qoiFromFields  The 7 QoI (order of timo.qoiNames) from fields on a grid x.
%  w_max, its location (3-point parabola refinement), M(0), max|M|, max|V|,
%  max foundation reaction k*|w|, strain energy (given).
[~, i] = max(w);
wm = w(i); xm = x(i);
if i > 1 && i < numel(x)
    xs = x(i-1:i+1); ws = w(i-1:i+1);
    c = [xs.^2, xs, ones(3,1)]\ws;
    if c(1) < 0
        xv = -c(2)/(2*c(1));
        if xv >= xs(1) && xv <= xs(3), xm = xv; wm = polyval(c, xv); end
    end
end
q = [wm, xm, M(1), max(abs(M)), max(abs(V)), k*max(abs(w)), strainEnergy];
end
