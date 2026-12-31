function outputFile = main(layout, method, source, stageOneOnly)
%MAIN SEE simulation. Run from the SEE directory.
if nargin < 1
    layout = 'parallel';
end
if nargin < 2
    method = 'PSO';
end
layout = validatestring(layout, {'parallel', 'orthogonal'});
method = validatestring(method, {'PSO', 'ES-0.4'});
root = fileparts(mfilename('fullpath'));
if nargin < 3
    source = 'archive';
end
if nargin < 4
    stageOneOnly = false;
end
locationFile = fullfile(root, 'data', 'in_u', 'data_2K_10D_1000N_2rng.mat');
if ~stageOneOnly && isempty(which('cvx_begin'))
    error('PAsecure:CVX', 'Stage two requires CVX with SDPT3 and MOSEK.');
end

% Table III and Section V. Distances in m, powers in W.
cfg.K = 2;
cfg.N = 2;
cfg.D = 10;
cfg.H = 3;
cfg.lambda = 3e8 / 6e9;
cfg.neff = 1.4;
cfg.delta = cfg.lambda / 2;
cfg.noisePower = 1e-10;   % -70 dBm. Normalize the channels once.
cfg.Pmax = 1;             % 30 dBm
cfg.Pc = 0.1;             % 20 dBm
cfg.offset = cfg.D / 6;   % Section III: parallel waveguides D/3 apart
cfg.zeta = 0;             % Phase only. Set to 0.0092 for the archive loss model.
cfg.particles = 5000;
cfg.inertia = 0.8;
cfg.learning = [1.5, 1.5];
cfg.maxVelocity = 3;
cfg.psoIterations = 100;
cfg.esStep = 0.4;
cfg.seed = 5;
cfg.initialRate = 0.1;    % Initialization only, not a constraint of P1/P2
cfg.scaIterations = 100;
cfg.tolerance = 1e-4;

locations = load(locationFile, 'psi_b_set', 'psi_eve_set');
users = locations.psi_b_set;
eves = locations.psi_eve_set;
count = size(users, 1);
assert(isequal(size(users), [count, cfg.K, 3]) && isequal(size(eves), [count, 3]), ...
    'Unexpected user or Eve coordinates.');
data.start_time = datestr(now, 'yyyymmdd_HHMMSS');
data.cfg = cfg;
data.mode = 1 + strcmp(layout, 'orthogonal');
data.method = method;
data.K = cfg.K;
data.N_T = 2;
data.N = cfg.N;
data.P_max = cfg.Pmax;
data.scheme = 4;
data.source = source;
data.stageOneOnly = stageOneOnly;
if strcmp(source, 'search')
    assert(strcmp(method, 'PSO'), 'For ES-0.4, supply SSR positions or use the archive.');
    positions = searchPositions(users, eves, layout, cfg);
else
    if strcmp(source, 'archive')
        file = fullfile(root, 'data', 'in_p', layout, [method, '.mat']);
    else
        file = source;
    end
    saved = load(file);
    assert(saved.mode == data.mode && saved.N == cfg.N && saved.K == cfg.K && ...
        saved.P_max == cfg.Pmax, 'Incompatible placement metadata.');
    if ~strcmp(source, 'archive')
        assert(strcmp(saved.method, method) && isequal(saved.cfg, cfg) && ...
            isequal(saved.locations, locations), 'Incompatible SSR run.');
    end
    positions = [saved.x_pin_1_set, saved.x_pin_2_set];
    assert(isequal(size(positions), [count, 2*cfg.N]), 'Unexpected placement dimensions.');
end
data.SEE1_set = nan(1, count);
data.SEE2_set = nan(1, count);
data.x_pin_1_set = positions(:, 1:cfg.N);
data.x_pin_2_set = positions(:, cfg.N+1:end);
data.w_set = complex(nan(count, 2, cfg.K));
data.z_set = complex(nan(count, 2));
data.status = strings(count, 1);
data.iterations = zeros(count, 1);

for i = 1:count
    x = reshape(positions(i, :), cfg.N, 2).';
    if any(~isfinite(x(:))) || any(abs(x(:)) > cfg.D + 1e-9) || ...
            any(diff(x, 1, 2) < cfg.delta - 1e-9, 'all')
        data.status(i) = "Invalid placement";
        continue
    end
    points = reshape(users(i, :, :), cfg.K, 3);
    [F, e] = loc2f(x, points, eves(i, :), layout, cfg);
    first = finess(F, e, cfg);
    data.SEE1_set(i) = first.SEE;
    if stageOneOnly
        data.status(i) = "Stage one only";
        continue
    end
    try
        [W, z, last, history, converged] = SCA_wz(F, e, cfg);
    catch err
        if ~strcmp(err.identifier, 'PAsecure:Solver')
            rethrow(err)
        end
        data.status(i) = string(err.message);
        continue
    end
    data.iterations(i) = numel(history);
    if converged
        data.status(i) = "Converged";
    else
        data.status(i) = "Iteration limit";
    end
    data.SEE2_set(i) = last.SEE;
    data.w_set(i, :, :) = reshape(W, 1, 2, cfg.K);
    data.z_set(i, :) = z.';
end
data.end_time = datestr(now, 'yyyymmdd_HHMMSS');
outputFile = [tempname(fullfile(root, 'data', 'out')), '.mat'];
save(outputFile, '-struct', 'data');
fprintf('Saved %s\n', outputFile);
end

function positions = searchPositions(users, eves, layout, cfg)
count = size(users, 1);
positions = zeros(count, 2 * cfg.N);
seed = cfg.seed;
K = cfg.K;
parfor i = 1:count
    stream = RandStream('mt19937ar', 'Seed', seed + i - 1);
    points = reshape(users(i, :, :), K, 3);
    x = PSO_x(points, eves(i, :), layout, cfg, stream);
    positions(i, :) = reshape(x.', 1, []);
end
end
