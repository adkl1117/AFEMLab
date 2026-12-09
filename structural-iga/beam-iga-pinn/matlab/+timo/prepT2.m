function ops = prepT2(ops)
%% timo.prepT2  Sparse copies of the Gauss-point basis matrices (speed of the active-set loop).
ops.S = struct('B0', sparse(ops.B0), 'B1', sparse(ops.B1), 'C0', sparse(ops.C0), 'C1', sparse(ops.C1));
end
