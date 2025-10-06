function [x_recovered]=adjust_x(x, D)
N = length(x);
Delta = 3e8/6e9/2;
B_max = 2*D-(N-1)*Delta;

x = min(max(x, -D), D);
x_sorted = sort(x(:));

delta = zeros(N,1);
delta(1) = x_sorted(1);
delta(2:end) = diff(x_sorted);

scale = B_max / max(B_max, sum(delta));
delta_scaled = scale * delta;

delta_scaled(2:end)=delta_scaled(2:end)+Delta;
x_recovered = cumsum(delta_scaled);
