function S = choose_measurements(A, m)
    A = full(A);
    M = size(A, 1);

    row_norm = sqrt(sum(A.^2, 2));
    safe_row_norm = row_norm;
    safe_row_norm(safe_row_norm == 0) = 1;
    cos_between_rows = (A * A') ./ (safe_row_norm * safe_row_norm');

    chosen = false(M, 1);
    S = zeros(m, 1);
    maxcos = zeros(M, 1);

    for t = 1:m
        score = row_norm .* (1 - maxcos);
        score(chosen) = -Inf;

        [~, k] = max(score);
        S(t) = k;
        chosen(k) = true;
        maxcos = max(maxcos, cos_between_rows(:, k));
    end
end