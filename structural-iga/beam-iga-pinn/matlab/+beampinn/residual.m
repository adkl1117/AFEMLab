function R = residual(b, mu, P)
%% beampinn.residual  Global weak-form residual, element by element
f = beampinn.fields(b, mu);  R = zeros(b.ops.ndof,1);
for e = 1:b.ops.grid.nel
    [r, loc] = beampinn.residualElem(b, f, e, P);
    R(loc) = R(loc) + r;
end
end
