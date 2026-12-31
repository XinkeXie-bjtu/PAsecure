function [W, z] = SCA_initialization_new(F, cfg)
% Original SOCP feasibility initializer. Rate threshold applies only here.
K = size(F, 1);
scale = sqrt(1 + 1 / (2^cfg.initialRate - 1));
cvx_begin quiet
    cvx_solver sdpt3
    variable W(2,K) complex
    variable z(2,1) complex
    subject to
        sum_square_abs(W(:)) + sum_square_abs(z) <= cfg.Pmax;
        for k = 1:K
            y = F(k, :) * W(:, k);
            imag(y) == 0;
            scale * real(y) >= norm([F(k, :) * W, F(k, :) * z, 1]);
        end
cvx_end
if ~ismember(cvx_status, {'Solved', 'Inaccurate/Solved'}) || ...
        any(~isfinite([W(:); z])) || norm(W, 'fro')^2 + norm(z)^2 > cfg.Pmax * (1 + 1e-5)
    error('PAsecure:Solver', 'Initialization failed (%s).', cvx_status);
end
end
