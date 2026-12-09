function [name, out] = runLocation(features, seed)
%% runLocation  Canonical T1 Deep Ritz run name and output directory.
key = 'dr';
if strcmp(features,'bl'), key = 'drbl'; end
name = sprintf('t1_%s_s%d',key,seed);
beamDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out = fullfile(beamDir,'results','runs_matlab',name);
end
