function genAllElem()
%% genAllElem  Regenerate every raw MATLAB data file with the element-wise solver (adapted from solveStraightTimoshenkoBeam.m)
%  into data/v3_elem (same file names as data/v2), set by AFEM_DATA_SUBDIR.
setenv('AFEM_DATA_SUBDIR', 'v3_elem'); setenv('AFEM_SOLVER', '');
for cs = {'T1', 'T2'}
    c = cs{1};
    exportOperators(c); genDataset(c); genReference(c); genChecks(c);
end
end
