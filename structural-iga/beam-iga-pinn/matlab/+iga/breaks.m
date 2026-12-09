function br = breaks(spec)
%% iga.breaks  Element boundaries on [0,1].
%  spec.type = 'uniform'    : spec.n elements
%  spec.type = 'end_graded' : from each end, first element h0, then growth^k, until layer_end is
%                             reached; spec.n_mid uniform elements in the middle (W2 task 3.1)
switch spec.type
    case 'uniform'
        br = linspace(0, 1, spec.n + 1);
    case 'end_graded'
        x = 0; h = spec.h0;
        while x(end) < spec.layer_end
            x(end + 1) = x(end) + h; h = h*spec.growth; %#ok<AGROW>
        end
        xr = 1 - fliplr(x);
        mid = linspace(x(end), xr(1), spec.n_mid + 1);
        br = [x(1:end-1), mid, xr(2:end)];
    otherwise
        error('unknown breaks type %s', spec.type);
end
br(1) = 0; br(end) = 1;
end
