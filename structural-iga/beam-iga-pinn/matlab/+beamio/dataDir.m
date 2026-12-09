function d = dataDir(ver)
%% beamio.dataDir  beam/data/<ver>/ (created if missing)
if nargin < 1, ver = 'v2'; end
ov = getenv('AFEM_DATA_SUBDIR');            % redirect the 'v2' file set (same file names) to another folder, e.g. v3_elem
if ~isempty(ov) && strcmp(ver, 'v2'), ver = ov; end
here = fileparts(mfilename('fullpath'));
d = char(java.io.File(fullfile(here, '..', '..', 'data', ver)).getCanonicalPath());
if ~exist(d, 'dir'), mkdir(d); end
end
