function [best, history] = PSO_x(users, eve, layout, cfg, stream)
%PSO_X FeaPSO placement on two waveguides, Algorithm 1.
n = cfg.N;
count = cfg.particles;
center = mean(users(:, 1:2), 1);
if strcmp(layout, 'parallel')
    center(2) = center(1);
end
v = 3 * rand(stream, count, 2*n) - 1.5;
x = repelem(center, n) + 2 * rand(stream, count, 2*n) - 1;
personal = zeros(size(x));
scores = -inf(count, 1);
history = zeros(1, cfg.psoIterations + 1);

% Algorithm 1. Evaluate the initial feasible swarm and every updated swarm.
for step = 0:cfg.psoIterations
    x(:, 1:n) = adjust_x(x(:, 1:n), cfg.D, cfg.delta);
    x(:, n+1:end) = adjust_x(x(:, n+1:end), cfg.D, cfg.delta);
    for i = 1:count
        candidate = reshape(x(i, :), n, 2).';
        [F, e] = loc2f(candidate, users, eve, layout, cfg);
        rates = finess(F, e, cfg);
        value = rates.SSR;
        if value > scores(i)
            personal(i, :) = x(i, :);
            scores(i) = value;
        end
    end
    [history(step + 1), index] = max(scores);
    target = personal(index, :);
    if step == cfg.psoIterations
        break
    end
    v = cfg.inertia * v ...
        + cfg.learning(1) * rand(stream, count, 1) .* (personal - x) ...
        + cfg.learning(2) * rand(stream, count, 1) .* (target - x);
    v = max(-cfg.maxVelocity, min(cfg.maxVelocity, v));
    x = x + v;
end
best = reshape(target, n, 2).';
end
