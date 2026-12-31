function r = finess(F, eve, cfg, W, z)
%FINESS Compute user rates, leakage, SSR and SEE from normalized channels.
% Without supplied beams, use the equal-power design (23) with zero AN.
if nargin == 3
    power = cfg.Pmax / size(F, 1);
    directions = (eye(size(F, 2)) + power * (F' * F)) \ F';
    lengths = vecnorm(directions, 2, 1);
    assert(all(isfinite(lengths) & lengths > 0), 'Undefined beamforming direction.');
    W = sqrt(power) * directions ./ lengths;
    z = zeros(2, 1);
end

% Equations (11)-(14). Interference excludes the desired stream.
received = abs(F * W).^2;
leakage = abs(eve * W).^2;
r.signal = diag(received);
r.leakSignal = leakage.';
received(1:size(F, 1)+1:end) = 0;
r.interference = 1 + abs(F * z).^2 + sum(received, 2);
eveInterference = 1 + abs(eve * z)^2 + ...
    (ones(size(F, 1)) - eye(size(F, 1))) * r.leakSignal;
r.user = log2(1 + r.signal ./ r.interference);
r.eve = log2(1 + r.leakSignal ./ eveInterference);
r.secure = max(r.user - r.eve, 0);
r.SSR = sum(r.secure);
r.power = norm(W, 'fro')^2 + norm(z)^2;
r.SEE = r.SSR / (r.power + cfg.Pc);
end
