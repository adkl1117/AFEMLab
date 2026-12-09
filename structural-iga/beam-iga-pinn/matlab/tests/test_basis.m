function tests = test_basis
tests = functiontests(localfunctions);
end
function setupOnce(~), setupPaths; end

function testPartitionOfUnity(tc)
for p = [2 3 4 5]
  for spec = {struct('type','uniform','n',9), struct('type','end_graded','h0',1e-3,'growth',1.5,'layer_end',0.11,'n_mid',20)}
    br = iga.breaks(spec{1}); ops = iga.operators(p, br, p + 1, 'mixed');
    tc.verifyLessThan(max(abs(sum(ops.B0, 2) - 1)), 1e-13);
    tc.verifyLessThan(max(abs(sum(ops.C0, 2) - 1)), 1e-13);
    tc.verifyLessThan(max(abs(sum(ops.Bx0, 2) - 1)), 1e-13);
    tc.verifyLessThan(max(abs(sum(ops.B1, 2))), 1e-10);     % derivative of unity
  end
end
end

function testDerivativesFiniteDifference(tc)
p = 4; br = iga.breaks(struct('type','uniform','n',7)); Xi = iga.knots(p, br);
x = [0.0123 0.3 0.5712 0.9];  h = 1e-6;
N0p = iga.basisMatrices(p, Xi, x + h, 0); N0m = iga.basisMatrices(p, Xi, x - h, 0);
N = iga.basisMatrices(p, Xi, x, 2);
tc.verifyLessThan(max(abs(((N0p{1} - N0m{1})/(2*h)) - N{2}), [], 'all'), 1e-6);
N1p = iga.basisMatrices(p, Xi, x + h, 1); N1m = iga.basisMatrices(p, Xi, x - h, 1);
tc.verifyLessThan(max(abs(((N1p{2} - N1m{2})/(2*h)) - N{3}), [], 'all'), 1e-5);
end

function testEndInterpolation(tc)
ops = iga.operators(4, iga.breaks(struct('type','uniform','n',5)), 5, 'mixed');
tc.verifyEqual(ops.Bx0(1, 1), 1, 'AbsTol', 1e-13); tc.verifyEqual(ops.Bx0(end, end), 1, 'AbsTol', 1e-9);
tc.verifyEqual(ops.Cx0(1, 1), 1, 'AbsTol', 1e-13);
end

function testGaussIntegralOfBasis(tc)
% int B0_i dxi = (Xi_{i+p+1} - Xi_i)/(p+1)
for p = [3 4]
  br = iga.breaks(struct('type','end_graded','h0',1e-3,'growth',1.5,'layer_end',0.11,'n_mid',12));
  ops = iga.operators(p, br, p + 1, 'mixed'); Xi = ops.knots_w;
  ex = (Xi(p+2:p+1+ops.nw) - Xi(1:ops.nw))/(p + 1);
  tc.verifyLessThan(max(abs(ops.B0'*ops.wq - ex(:))), 1e-13);
end
end

function testSpanC0EqualsSpanB1(tc)
% The reason mixed order does not lock: span{C0} = span{B1}
for p = [2 3 4 5]
  br = iga.breaks(struct('type','end_graded','h0',1e-3,'growth',1.5,'layer_end',0.11,'n_mid',8));
  ops = iga.operators(p, br, p + 2, 'mixed');
  c = ops.C0\ops.B1;                       % least squares projection of B1 onto span C0
  tc.verifyLessThan(norm(ops.C0*c - ops.B1, 'fro')/norm(ops.B1, 'fro'), 1e-12);
  % and not for equal order (theta space strictly larger -> B1 also inside, but C0 has extra dofs)
  ope = iga.operators(p, br, p + 2, 'equal');
  tc.verifyGreaterThan(ope.nt, ops.nt);
end
end
