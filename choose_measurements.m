function S = choose_measurements(A, m)
    A = full(A);
    M = size(A, 1);

    nrm = sqrt(sum(A.^2, 2));
    nrm_safe = nrm;
    nrm_safe(nrm_safe == 0) = 1;
    C = (A * A') ./ (nrm_safe * nrm_safe');

    chosen = false(M, 1);
    S = zeros(m, 1);
    maxcos = zeros(M, 1);
    sumcos = zeros(M, 1);

    for t = 1:m
        meancos = sumcos / max(t-1, 1);
        score = nrm .* (1 - maxcos) .* (1 - meancos);
        score(chosen) = -Inf;

        [~, k] = max(score);
        S(t) = k;
        chosen(k) = true;
        maxcos = max(maxcos, C(:, k));
        sumcos = sumcos + C(:, k);
    end
end