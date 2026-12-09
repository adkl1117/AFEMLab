function R = addCheck(R, name, value, tol, mode)
% Append a check row {name, value, tol, ok, sym}. mode 'max' (default): pass if value <= tol;
% 'min': pass if value >= tol. Tolerances are written BEFORE results are looked at.
if nargin < 5, mode = 'max'; end
if strcmp(mode, 'max'), ok = value <= tol; sym = '<=';
else, ok = value >= tol; sym = '>='; end
ok = ok && isfinite(value);
R(end + 1, :) = {name, value, tol, ok, sym};
end
