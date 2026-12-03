function [y, v] = measure(A,x,nu)
m = size(A,1);
v = nu * norm(A*x)/sqrt(m)*randn(m,1);
y = A * x + v;
end

