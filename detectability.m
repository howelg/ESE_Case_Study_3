function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask)
    m = size(A, 1);
    n = size(A, 2);
    M = A'*A + lambda*eye(n);

    a = max(delta);

    % signal
    Rdelta = M \ (A' * (A*delta));
    CR = max(Rdelta) / a;

    % noise
    ndraws = 10;
    nbg = sum(bgmask);                
    vals = zeros(nbg, ndraws);         

    for t = 1:ndraws
        v = nu * randn(m, 1);
        z = M \ (A' * v);
        vals(:, t) = z(bgmask);
    end
    sig = std(vals(:));         

    CNR = a * CR / sig;
end