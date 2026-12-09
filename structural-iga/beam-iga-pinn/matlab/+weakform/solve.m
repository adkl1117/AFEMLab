function P = solve(d, mu)
%% weakform.solve  Galerkin solution of the weak form, rows P(b,:) for mu (B x 3)
P = zeros(size(mu,1), d.nDOF);  f = d.free;
for b = 1:size(mu,1)
    [K, F] = weakform.matrices(d, mu(b,:));
    P(b,f) = (K(f,f)\F(f))';
end
end
