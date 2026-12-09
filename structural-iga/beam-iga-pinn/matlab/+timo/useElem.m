function tf = useElem(ops)
%% timo.useElem  true if the element-wise assembly (ops.grid, adapted from solveStraightTimoshenkoBeam.m) is used.
%  Environment variable AFEM_SOLVER=legacy selects the earlier global-operator assembly (kept only for cross-checks).
tf = isfield(ops, 'grid') && ~strcmp(getenv('AFEM_SOLVER'), 'legacy');
end
