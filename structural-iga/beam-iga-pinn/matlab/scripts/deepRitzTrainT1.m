function rec = deepRitzTrainT1(variant, seeds, varargin)
%% deepRitzTrainT1  Train DR or DR-BL sequentially, seeds 0:2 by default.
% Example: deepRitzTrainT1('dr',0,adamSteps=10,lbfgsIters=0,batch=4,saveRun=false)
if nargin < 1, variant = 'dr'; end
if nargin < 2, seeds = 0:2; end
variant = validatestring(variant,{'dr','dr-bl','drbl'});
validateattributes(seeds,{'double'},{'vector','integer','nonnegative','nonempty'});
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
setupPaths();
features = 'none';
if ~strcmp(variant,'dr'), features = 'bl'; end
rec = cell(size(seeds));
for i = 1:numel(seeds)
    [~,rec{i}] = deepritz.train(features,seeds(i),varargin{:});
end
end
