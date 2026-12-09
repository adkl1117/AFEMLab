function [v, xv] = peak(x, y)
%% timo.peak  max |y| on a grid with 3-point parabolic refinement of the extremum (returns |value| and location).
y = y(:); x = x(:);
[~, i] = max(abs(y)); v = abs(y(i)); xv = x(i);
if i > 1 && i < numel(x)
    xs = x(i-1:i+1); ys = abs(y(i-1:i+1));
    c = [xs.^2, xs, ones(3, 1)]\ys;
    if c(1) < 0
        t = -c(2)/(2*c(1));
        if t >= xs(1) && t <= xs(3), xv = t; v = polyval(c, t); end
    end
end
end
