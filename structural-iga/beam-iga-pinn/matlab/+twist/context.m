function c = context()
here = fileparts(mfilename('fullpath'));
beam = fileparts(fileparts(here));
c.root = fullfile(beam, 'tower'); c.beam = beam;   % group tower model (T4) lives in beam/tower
addpath(c.root); addpath(fileparts(here)); setupPaths();
path = fullfile(c.root, 'params.json');
c.prm = jsondecode(fileread(path));
fid = fopen(path,'rb'); bytes = fread(fid,inf,'*uint8'); fclose(fid);
md = java.security.MessageDigest.getInstance('SHA-256'); md.update(bytes);
c.sha = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2).', 1, []));
c.nu = c.prm.structure.nu.value;
c.a = c.prm.geometry.a0.value/2; c.b = c.prm.geometry.b0.value/2;
c.sec = ellipseSectionProperties(c.a, c.b, c.nu);
c.E = equivalentModulus(c.prm, c.sec);
c.pU = 3; c.nel = 15; c.Uref = 40;
end

