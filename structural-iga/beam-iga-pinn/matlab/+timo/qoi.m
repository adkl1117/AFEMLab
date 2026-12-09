function [q, F] = qoi(ops, sol)
%% timo.qoi  QoI vector of a solution struct: T1 from timo.solve (timo.qoiNames), T2 from timo.solveT2 (timo.qoiNamesT2).
if isfield(sol, 'chi')
    [q, F] = timo.qoiT2(ops, sol);
    return
end
F = timo.fieldsFine(ops, sol.P, sol.sec);
q = timo.qoiFromFields(F.x, F.w, F.M, F.V, sol.sec.k, sol.strainEnergy);
end
