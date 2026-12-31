function [W, z, result, history, converged] = SCA_wz(F, eve, cfg)
%SCA_WZ Algorithm 2. Channels are already divided by the noise std.
K = size(F, 1);
[W0, z0] = SCA_initialization_new(F, cfg);
previous = finess(F, eve, cfg, W0, z0);
history = nan(1, cfg.scaIterations);
converged = false;
for iteration = 1:cfg.scaIterations
    % Evaluate the expansion point from numeric beams, never CVX expressions.
    a0 = log(max(previous.signal ./ previous.interference, eps));
    b0 = log(previous.interference);
    beta0 = previous.eve;
    f0 = log(max(previous.leakSignal, eps));
    h0 = log(previous.power + cfg.Pc);
    g0 = log(max(previous.secure, eps)) - h0;

    cvx_begin quiet
        cvx_solver mosek
        variable W(2,K) complex
        variable z(2,1) complex
        variables alpha(K) beta(K) a(K) b(K) c(K) d(K) f(K)
        powerTx = sum_square_abs(W(:)) + sum_square_abs(z);
        variables efficiency(K) g(K) h(K)
        maximize(sum(efficiency))
        subject to
            powerTx <= cfg.Pmax;
            alpha >= beta;
            beta >= 0;
            c + d >= f;
            % (35), (37)
            exp(a0) .* (1 + a - a0) >= exp(log(2) * alpha) - 1;
            2.^beta0 .* (1 + log(2) * (beta - beta0)) >= exp(c) + 1;
            for k = 1:K
                others = [1:k-1, k+1:K];
                interference = [W(:, others), z];
                oldEve = eve * [W0(:, others), z0];
                oldUser = F(k, :) * W0(:, k);
                % (36), (38)-(40). Include AN in both interference terms.
                exp(b0(k)) * (1 + b(k) - b0(k)) >= ...
                    sum_square_abs(F(k, :) * interference) + 1;
                2 * real((eve * interference) * oldEve') ...
                    - norm(oldEve)^2 + 1 >= exp(d(k));
                2 * real(conj(oldUser) * (F(k, :) * W(:, k))) ...
                    - abs(oldUser)^2 >= exp(a(k) + b(k));
                exp(f0(k)) * (1 + f(k) - f0(k)) >= square_abs(eve * W(:, k));
            end
            % P2D uses a separate ratio for every user, (43)-(48).
            alpha - beta >= exp(g + h);
            exp(g0) .* (1 + g - g0) >= efficiency;
            exp(h0) * (1 + h - h0) >= powerTx + cfg.Pc;
    cvx_end
    checkSolution(cvx_status, W, z, cfg.Pmax);
    result = finess(F, eve, cfg, W, z);
    history(iteration) = result.SEE;
    if iteration > 1 && abs(history(iteration) - history(iteration-1)) < cfg.tolerance
        converged = true;
        break
    end
    previous = result;
    W0 = W;
    z0 = z;
end
history = history(1:iteration);
end

function checkSolution(status, W, z, budget)
if ~ismember(status, {'Solved', 'Inaccurate/Solved'}) || ...
        any(~isfinite([W(:); z])) || norm(W, 'fro')^2 + norm(z)^2 > budget * (1 + 1e-5)
    error('PAsecure:Solver', 'Invalid solution or power budget violation (%s).', status);
end
if strcmp(status, 'Inaccurate/Solved')
    warning('PAsecure:Precision', 'CVX reported %s.', status);
end
end
