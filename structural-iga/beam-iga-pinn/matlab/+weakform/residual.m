function R = residual(d, mu, P)
%% weakform.residual  Global weak-form residual, assembled element by element
% mu (1 x 3), P (nDOF x 1). R is zero on d.free for the Galerkin solution;
% on d.fixed it holds the support reactions.
s = weakform.fields(d, mu);
R = zeros(d.nDOF,1);
for e = 1:d.nEl
    [r, loc] = weakform.residualElem(d, s, e, P);
    R(loc) = R(loc) + r;
end
end
