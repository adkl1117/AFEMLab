function setupPaths()
%% setupPaths  Add cane (read-only, external) and this code base to the MATLAB path.
% cane location, in this order:
%   1. environment variable CANE_PATH, e.g. setenv('CANE_PATH','D:\src\cane')
%   2. <repository root>/third_party/cane
%   3. a folder 'cane' next to the repository folder
here = fileparts(mfilename('fullpath'));                      % .../structural-iga/beam-iga-pinn/matlab
repo = fullfile(here, '..', '..', '..');
cands = {getenv('CANE_PATH'), fullfile(repo,'third_party','cane'), fullfile(repo,'..','cane')};
cane = '';
for i = 1:numel(cands)
    if ~isempty(cands{i}) && isfolder(fullfile(cands{i}, 'CAGDKernel')), cane = cands{i}; break; end
end
if isempty(cane)
    error('setupPaths:cane', ['cane not found. Set CANE_PATH to your cane checkout, ' ...
        'e.g. setenv(''CANE_PATH'',''D:\src\cane''). See README.md, Requirements.']);
end
cane = char(java.io.File(cane).getCanonicalPath());
addpath(fullfile(cane, 'generalMath'));
addpath(fullfile(cane, 'CAGDKernel', 'CAGDKernel_basisFunctions'), ...
        fullfile(cane, 'CAGDKernel', 'CAGDKernel_geometryResolutionRefinement'), ...
        fullfile(cane, 'CAGDKernel', 'CAGDKernel_baseVectors'), ...
        fullfile(cane, 'CAGDKernel', 'CAGDKernel_BSplineCurve'));
addpath(genpath(fullfile(cane, 'isogeometricBeamAnalysis')));
addpath(fullfile(cane, 'equationSystemSolvers'));
addpath(here);
end
