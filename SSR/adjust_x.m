function x = adjust_x(x, D, delta)
%ADJUST_X Apply (20)-(22) independently to each row (one guide).
% Measure the first gap from the feed at -D. Reserve N-1 guard intervals.
n = size(x, 2);
budget = 2 * D - (n - 1) * delta;
if budget < 0
    error('PAsecure:Spacing', 'The requested PAs do not fit on the guide.');
end
ordered = sort(min(max(x, -D), D), 2);
gaps = [ordered(:, 1) + D, diff(ordered, 1, 2)];
if budget == 0
    gaps(:) = 0;
else
    gaps = gaps .* (budget ./ max(budget, sum(gaps, 2)));
end
x = min(D, -D + cumsum(gaps, 2) + (0:n-1) * delta);
end
