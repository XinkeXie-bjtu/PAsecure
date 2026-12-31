function [best, bestScore] = ES_x(users, eve, layout, cfg)
% The published ES benchmark uses two PAs per guide and a 0.4 m grid.
assert(cfg.N == 2 && cfg.esStep == 0.4, 'ES-0.4 requires N = 2 and step 0.4.');
bestScore = -inf;
for a = -cfg.D:cfg.esStep:cfg.D
    for b = a+cfg.delta:cfg.esStep:cfg.D
        for c = -cfg.D:cfg.esStep:cfg.D
            for d = c+cfg.delta:cfg.esStep:cfg.D
                candidate = [a, b; c, d];
                [F, e] = loc2f(candidate, users, eve, layout, cfg);
                rates = finess(F, e, cfg);
                value = rates.SSR;
                if value > bestScore
                    bestScore = value;
                    best = candidate;
                end
            end
        end
    end
end
if ~isfinite(bestScore)
    error('PAsecure:Grid', 'The ES grid contains no feasible candidate.');
end
end
