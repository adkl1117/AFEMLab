function test_deepritz()
%% test_deepritz  Pre-training gates C1-C4 for T1 DR and DR-BL.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
setupPaths();
oldThreads = maxNumCompThreads(1);
restoreThreads = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
b = beampinn.problem('T1');
ds = beampinn.dataset('T1','test');
P = ds.P(1:20,:);
mu = ds.MU(1:20,:);
f = beampinn.fields(b,mu);
ref = deepritz.igaField(b.ops,P);
[~,~,expected] = beampinn.residualBatch(b,f,P);
Pi = deepritz.energy(ref,f,b.ops.wq);
nBad = 0;
check('C1 IGA potential energy',max(abs(Pi - expected)./abs(expected)),1e-12);

% C2-C4 use independent parameters, including a thin right-end shear layer.
muCheck = beamio.unitToMu(b.prm,[0.25 0.30 0.35 0.40; ...
    0.02 0.99 0.99 0.80; 0.70 0.60 0.52 0.20],'T1');
muSmoke = beamio.unitToMu(b.prm,[0.3 0.3 0.3 0.2; 0.7 0.6 0.6 0.7],'T1');
x = [0.001 0.007 0.03 0.19 0.52 0.83 0.97 0.994 0.999];
for features = {'none','bl'}
    key = features{1};
    m = deepritz.init(b,key,0);

    u = deepritz.field(m,muCheck,[0 1]);
    s = beampinn.amplitude(b,muCheck,m.p.amp,m.p.coef);
    boundary = abs([u.w(:,1),u.th(:,1),u.w(:,2)])./s;
    check(['C2 ' key ' |BC|/s'],max(boundary(:)),1e-14);

    hx = 5e-7;
    u = deepritz.field(m,muCheck,x);
    plus = deepritz.field(m,muCheck,x + hx,false);
    minus = deepritz.field(m,muCheck,x - hx,false);
    fdw = (plus.w - minus.w)/(2*hx);
    fdt = (plus.th - minus.th)/(2*hx);
    check(['C3 ' key ' spatial w derivative'],max(relativeRows(u.dw,fdw)),1e-7);
    check(['C3 ' key ' spatial theta derivative'],max(relativeRows(u.dth,fdt)),1e-7);

    % Compare a traced 2+1 split to the unblocked numeric objective.
    [~,g] = deepritz.loss(m,muCheck,2);
    rs = RandStream('mt19937ar','Seed',101);
    h = 1e-4;
    base = m.net.theta;
    directional = zeros(20,1);
    for j = 1:numel(directional)
        d = randn(rs,size(base));
        d = d/norm(d);
        m.net.theta = base + h*d;
        vp = deepritz.loss(m,muCheck);
        m.net.theta = base - h*d;
        vm = deepritz.loss(m,muCheck);
        fd = (vp - vm)/(2*h);
        ad = g.'*d;
        directional(j) = abs(ad - fd)/max([abs(ad),abs(fd),realmin]);
    end
    check(['C3 ' key ' parameter gradient, max of 20 directions'],max(directional),1e-6);
    m.net.theta = base;

    smoke(m,muSmoke,key);
end
if nBad ~= 0
    error('deepritz:TestFailed','%d Deep Ritz checks failed.',nBad);
end

    function check(label,value,tolerance)
        ok = isfinite(value) && value <= tolerance;
        report(label,value,'<=',tolerance,ok);
    end

    function report(label,value,op,tolerance,ok)
        nBad = nBad + ~ok;
        labels = {'FAIL','PASS'};
        fprintf('%s  %-52s %+.4e (threshold %s %.1e)\n', ...
            labels{1+ok},label,value,op,tolerance);
    end

    function smoke(model,batch,key)
        first = deepritz.loss(model,batch);
        state = [];
        nonfinite = double(~isfinite(first));
        last = first;
        for it = 1:200
            [value,gradient] = deepritz.loss(model,batch);
            nonfinite = nonfinite + nnz(~isfinite([value;gradient]));
            if nonfinite > 0, break; end
            lr = 1e-5 + 0.5*(1e-3 - 1e-5)*(1 + cos(pi*(it - 1)/199));
            [model.net.theta,state] = pinn.adamStep(model.net.theta,gradient,state,lr);
            nonfinite = nonfinite + nnz(~isfinite([model.net.theta;state.m;state.v]));
            if nonfinite > 0, break; end
        end
        if nonfinite == 0
            last = deepritz.loss(model,batch);
            nonfinite = double(~isfinite(last));
        end
        check(['C4 ' key ' nonfinite values'],nonfinite,0);
        change = last - first;
        fprintf('      %s smoke initial loss %+.6e, final loss %+.6e\n',key,first,last);
        report(['C4 ' key ' loss change in 200 steps'],change,'<',0,isfinite(change) && change < 0);
    end
end

function r = relativeRows(actual,expected)
r = vecnorm(actual - expected,2,2)./vecnorm(expected,2,2);
end
