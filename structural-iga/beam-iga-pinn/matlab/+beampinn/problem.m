function b = problem(cs)
%% beampinn.problem  Discretisation of the planar beam weak form, case 'T1' or 'T2'
% Find (w,th) such that for all admissible test functions (v,eta)
%   int  e eta' th' + (a/phi)(v' - eta)(w' - th) + k v g(w) - q v  dx = 0
%   g(w) = w (T1, bilateral)  or  max(w,0) (T2, tensionless)
% Mixed-order B-splines from beamio.prodOps; P = T*Pfree satisfies the supports.
[b.ops, b.T, b.free, b.prm, b.sha] = beamio.prodOps(cs);
b.cs = cs;  b.T = full(b.T);
end
