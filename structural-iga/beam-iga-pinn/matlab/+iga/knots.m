function Xi = knots(p, br)
%% iga.knots  Open knot vector of degree p, interior breaks single (C^{p-1}).
br = br(:)';
Xi = [zeros(1, p), br, ones(1, p)];
end
