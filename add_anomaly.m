function X1 = add_anomaly(X0, c, r, a)
    n = length(X0);
    p = sqrt(n);

    k = (1:n)';                    
    i = mod(k-1, p) + 1;           
    j = floor((k-1)/p) + 1;        

    xk = (j - 0.5)/p;              
    yk = 1 - (i - 0.5)/p;

    dist = p * sqrt((xk - c(1)).^2 + (yk - c(2)).^2);   % = distance in pixels
    inside = dist <= r;            

    X1 = X0(:) + a * inside;
end