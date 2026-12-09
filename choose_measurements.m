function [S] = choose_measurements(A,m)

M = size(A, 1);
n = size(A, 2);

coverage = zeros(n,1);
chosen = false(M, 1);
S = zeros(m, 1);

A_squared = A.^2;

    for t = 1:m
        w = 1 ./ (coverage + 1e-6);
        score = A_squared * w;
        score(chosen) = -Inf;

        [~, k] = max(score);
        S(t) = k;
        chosen(k) = true;
        coverage = coverage + A_squared(k, :)';
    end
end