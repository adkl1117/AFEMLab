function [prm, sha, file] = readParams()
%% beamio.readParams  Read beam/params.json; sha = SHA-256 of the file bytes (same definition in Python).
here = fileparts(mfilename('fullpath'));
file = char(java.io.File(fullfile(here, '..', '..', 'params.json')).getCanonicalPath());
txt = fileread(file);
prm = jsondecode(txt);
fid = fopen(file, 'r'); b = fread(fid, Inf, '*uint8'); fclose(fid);
md = java.security.MessageDigest.getInstance('SHA-256'); md.update(b);
sha = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end
