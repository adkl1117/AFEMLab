%% runCaneBaseline  Reproduce the cane 2D Timoshenko cantilever table (W2-B step 1).
% Uniform pressure, L = 4, E = 1e7, nu = .3, alpha = 5/6, b = .1, h = L/(L/h).
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths; 
rows = []; 
Lh = [5 40 1000]; ps = [2 3 4]; nels = [3 15 63];
fprintf('%6s %2s %4s %12s %12s\n','L/h','p','nel','errTip_w','errTip_beta');
for a = 1:numel(Lh)
 for ip = 1:numel(ps)
  for ie = 1:numel(nels)
   p = ps(ip); n = nels(ie); L = 4; h = L/Lh(a);
   [errW, errB, nelCheck] = runOne(L, h, p, n);
   assert(nelCheck == n, 'element count mismatch');
   rows(end+1,:) = [Lh(a) p n errW errB]; %#ok<SAGROW>
   fprintf('%6g %2d %4d %12.3e %12.3e\n', Lh(a), p, n, errW, errB);
  end
 end
end
save(fullfile(fileparts(mfilename('fullpath')),'..','..','results','caneBaseline.mat'),'rows');

function [errW, errB, nel] = runOne(L, h, p, n)
 Xi = [0 0 1 1]; CP = [0 0 0 1; L 0 0 1];
 [Xi, CP, p] = degreeElevateBSplineCurve(1, Xi, CP, p-1, '');
 [Xi, CP] = knotRefineUniformlyBSplineCurve(n, p, Xi, CP, '');
 nel = numel(unique(Xi)) - 1;
 par.EYoung = 1e7; par.Nu = .3; par.GShear = par.EYoung/(2*(1+par.Nu));
 par.alpha = 5/6; par.b = .1; par.h = h; par.A = par.b*h; par.I = par.b*h^3/12; par.Aq = par.alpha*par.A;
 an.type = 'Timoshenko'; int.type = 'default';
 homDOFs = [];
 for dir = 1:3, homDOFs = findDofsForTimoshenkoBeams2D(homDOFs, [Xi(1) Xi(p+1)], dir, CP); end
 NBC.noCnd = 1; NBC.xiLoadExtension = {[0 1]}; NBC.etaLoadExtension = {'undefined'};
 pLoad = -1e2; NBC.loadAmplitude = {pLoad}; NBC.computeLoadVct = {'computeLoadVctLinePressureVectorForIGATimoshenkoBeam2D'};
 NBC.loadDirection = {2}; NBC.isFollower(1,1) = false; NBC.isTimeDependent(1,1) = false;
 dHat = solve_IGABeamLinear2D(an, p, Xi, CP, homDOFs, NBC, par, false, @solve_LinearSystemMatlabBackslashSolver, int, '');
 x = L; q = abs(pLoad);
 wRef = (q*L*x - q*x^2/2)/par.GShear/par.Aq - (-q*x^4/24 + q*L*x^3/6 - q*L^2*x^2/4)/par.EYoung/par.I;
 bRef = -q*x^3/6/par.EYoung/par.I;
 errW = abs(abs(dHat(end-1)) - wRef)/abs(wRef);
 errB = abs(dHat(end) - bRef)/abs(bRef);
end
