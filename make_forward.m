function A = make_forward(P, Q, D, w)

U = D - Q;
c = sum(Q.*U,2);

numerator = U * P' - c * ones(1, size(P,1));
tau = min(1,max(0,numerator ./ vecnorm(U, 2, 2).^2));

dx = P(:,1)' - (Q(:,1) + tau.*U(:,1));
dy = P(:,2)' - (Q(:,2) + tau.*U(:,2));
dist2 = dx.^2 + dy.^2;

A = exp(-dist2 ./ (2* w^2));

end