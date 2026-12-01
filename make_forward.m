function A = make_forward(P, Q, D, w)

U = D - Q;
c = sum(Q.*U,2);

numerator = U * P' - c * ones(length(c))';
tau = min(1,max(0,numerator ./ vecnorm(U, 2, 2)^2));
dist = norm(P - (Q + tau.*U));

A = exp(-dist^2 / 2* w^2);

end