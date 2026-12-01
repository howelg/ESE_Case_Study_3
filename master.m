clearvars;
close all;

bench.p = 16;
bench.n = 256;
bench.q = 12;
bench.m = 864;
bench.sharp = 0.8;
bench.blurry = 2;

clinical.p = 64;
clinical.n = 4096;
clinical.q = 32;
clinical.m = 6144;
clinical.sharp = 0.75;
clinical.blurry = 3;

%% Making Q and D

Q = zeros((bench.q)*4, 2);

for i = 1:bench.q
    Q(i,1) = i / bench.q;
end

for i = 1:bench.q
    Q(bench.q + i,2) = i / bench.q;
end

for i = 1:bench.q
    Q(2*bench.q + i,1) = i / bench.q;
end

for i = 1:bench.q
    Q(3*bench.q + i,2) = i / bench.q;
end

Q(bench.q:2*bench.q,1) = 1;
Q(2*bench.q:3*bench.q,2) = 1;

plot(Q(:, 1), Q(:, 2), 'o');

D = Q;

