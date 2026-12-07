function [xh] = reg_recon(A, y ,lambda)

%{
A_hat = [A;sqrt(lambda) * eye(size(A))];
y_hat = [y; zeros(size(y))];

A_psuedo = A_hat' * inv(A_hat * A_hat');

xh = A_psuedo * y_hat;
%}

xh = (A' * A + lambda * eye(size(A, 2))) \ (A' * y);

end