function s = meta(prm, sha, generator, ops, caseName, extra)
%% beamio.meta  JSON string with the fields required by the Python reader (schema v1).
m = struct('schema_version', prm.schema_version, 'generator', generator, 'created', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
    'params_sha', sha, 'p', ops.p, 'nel', ops.nel, 'ng', ops.ng, 'case', caseName, 'formulation', prm.formulation);
if nargin >= 6 && ~isempty(extra)
    fn = fieldnames(extra);
    for i = 1:numel(fn), m.(fn{i}) = extra.(fn{i}); end
end
s = jsonencode(m);
end
