function [F, eve] = loc2f(x, users, eavesdropper, layout, cfg)
%LOC2F Rows are noise-normalized effective channels h^H G, (2)-(10).
% x is 2-by-N. Preserve the archive's guide order (x first, then y).
s = x(1, :).';
t = x(2, :).';
one = ones(cfg.N, 1);
height = cfg.H * one;
switch layout
    case 'parallel'
        pa = [s, cfg.offset * one, height; t, -cfg.offset * one, height];
    case 'orthogonal'
        pa = [s, 0 * one, height; 0 * one, t, height];
    otherwise
        error('PAsecure:Layout', 'Unknown placement %s.', layout);
end

% The feed is at -D on each axis. Both propagation phases are negative.
gamma = cfg.zeta + 1i * 2 * pi * cfg.neff / cfg.lambda;
g = exp(-gamma * ([s, t] + cfg.D)) / sqrt(cfg.N);
G = blkdiag(g(:, 1), g(:, 2));
receivers = [users; eavesdropper];
H = complex(zeros(size(receivers, 1), 2 * cfg.N));
for k = 1:size(receivers, 1)
    distance = vecnorm(pa - receivers(k, :), 2, 2);
    H(k, :) = (exp(-1i * 2 * pi * distance / cfg.lambda) ./ distance).';
end
effective = (cfg.lambda / (4 * pi * sqrt(cfg.noisePower))) * (H * G);
F = effective(1:end-1, :);
eve = effective(end, :);
end
