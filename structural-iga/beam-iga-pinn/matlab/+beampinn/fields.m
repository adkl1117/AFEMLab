function f = fields(b, mu, x)
%% beampinn.fields  Section and load at points x (default Gauss points), B x G
if nargin < 3, x = b.ops.xi_g; end
x = x(:)';
f.a = 1 - (1 - mu(:,1)).*x;  f.e = f.a.^3;  f.phi = mu(:,2);  f.k = mu(:,3);
if strcmp(b.cs,'T1'), f.q = 1 + mu(:,4).*x;
else, f.q = exp(-((x - mu(:,4))/0.05).^2); end
end
