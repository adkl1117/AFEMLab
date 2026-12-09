function [F, aux] = fields(m, xi, mu, needD)
%% collocpinn.fields  w, th, M, V (B x G x 4) with hard BC; xi is B x G or 1 x G
B = size(mu,1);  if size(xi,1) == 1, xi = repmat(xi,B,1); end
G = size(xi,2);  un = beampinn.normalize(m.b, mu);
inp = [2*xi(:) - 1, repmat(un,G,1)];            % column order: sample fastest
tan = zeros(size(inp));  tan(:,1) = 2;
[o, d, aux.c] = collocpinn.forward(m.net, inp, tan);
o = reshape(o,B,G,4);  d = reshape(d,B,G,4);
S = exp(beampinn.ampFeatures(mu)*m.sc);          % B x 4
g  = cat(3, xi.*(1-xi), xi, 1-xi, ones(B,G)).*reshape(S,B,1,4);
gd = cat(3, 1-2*xi, ones(B,G), -ones(B,G), zeros(B,G)).*reshape(S,B,1,4);
F = g.*o;  aux.g = g;  aux.gd = gd;  aux.S = S;
if nargin > 3 && needD, aux.dF = gd.*o + g.*d; end
end
