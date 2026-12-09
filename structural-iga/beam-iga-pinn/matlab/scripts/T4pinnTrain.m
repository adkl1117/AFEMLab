function T4pinnTrain(runs)
%% T4pinnTrain  Train T4 IGA-PINNs, single thread. Default: weak and energy, seeds 0-2
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  twist.context();
maxNumCompThreads(1);
if nargin < 1, runs = {'weak',0;'weak',1;'weak',2;'energy',0;'energy',1;'energy',2}; end
for i = 1:size(runs,1), twistpinn.train(runs{i,1}, runs{i,2}); end
end
