function [q, F] = qoiT2(ops, sol)
%% timo.qoiT2  QoI of a tensionless solution (names: timo.qoiNamesT2).
%  w_max (3-point refined) and position, max|M|, max|V| (3-point refined extrema, 'timo.peak': the unrefined grid maximum has
%  a sampling error ~1e-5 that is larger than the discretisation error of a good mesh), R_max = k w_max (refined, >= 0),
%  strain energy (incl. foundation), contact_len = sum wq*chi (discrete), contact_len_fine / x_a / x_b / n_seg from the zero
%  crossings of w on the fine grid (linear interpolation), lift_max = -min w.
F = timo.fieldsFine(ops, sol.P, sol.sec);
x = F.x; w = F.w;
q0 = timo.qoiFromFields(x, w, F.M, F.V, sol.sec.k, sol.strainEnergy);  % [wm xm M0 Mmax Vmax Rmax Es]
Mmax = timo.peak(x, F.M); Vmax = timo.peak(x, F.V);
Rmax = sol.sec.k*max(q0(1), 0);
[xa, xb, ns, Lf] = timo.contactSegments(x, w);
q = [q0(1), q0(2), Mmax, Vmax, Rmax, sol.strainEnergy, sum(ops.wq.*sol.chi), Lf, xa, xb, ns, -min(w)];
end
