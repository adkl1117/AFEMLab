function d = resultsDir()
here = fileparts(mfilename('fullpath'));
d = char(java.io.File(fullfile(here, '..', '..', 'results')).getCanonicalPath());
if ~exist(d, 'dir'), mkdir(d); end
end
