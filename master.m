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

Q = zeros(bench.m, 2);
D = zeros(bench.m, 2);

q = bench.q;
sensors = zeros(q*4, 2);
spacing = ((1:q).' - 0.5) / q;

sensors(1:q, 1)        = spacing; 
sensors(q+1:2*q, :)    = [ones(q, 1), spacing]; 
sensors(2*q+1:3*q, :)  = [spacing, ones(q, 1)];
sensors(3*q+1:4*q, 2)  = spacing;

hold on;
plot(sensors(:, 1), sensors(:, 2), 'o');

% for i = 1:bench.q
%     start_index = (i - 1) * 3 * bench.q + 1;
%     end_index = i * 3 * bench.q;
%     Q(start_index:end_index) = sensors(i,:);
% 
%     start_index = 3* bench.q + (i - 1) * 3 * bench.q + 1;
%     end_index = 3* bench.q + (i * 2 * bench.q);
%     Q(start_index:end_index) = sensors(i,:);
% end

row = 1;

for edge_i = 1:3
    for i = 1:q
        index_i = (edge_i - 1)*q + i;
        for edge_j = (edge_i + 1):4
            for j = 1:q
                index_j = (edge_j - 1)*q + j;
                
                Q(row, :) = sensors(index_i, :);
                D(row, :) = sensors(index_j, :);
                row = row + 1;
            end
        end
    end
end


%% Making P 

P = zeros(bench.n, 2);
for i = 1:bench.p
    for j = 1:bench.p
        k = i + (j-1)*(bench.p);
        l = (j-0.5)/bench.p;
        r = 1- ((i - 0.5)/bench.p);
        P(k, :) = [l, r];
    end
end


%% Making A

% A_bench_blurry = make_forward(P, Q, D, bench.blurry);

%% grid
x = linspace(0, 1, bench.p + 1);
y = linspace(0, 1, bench.p + 1);

[X, Y] = meshgrid(x, y);

plot(X, Y, 'k', X', Y', 'k');

axis equal;
xlim([0 1]);
ylim([0 1]);
title('Sensors and Grid');

figure;
hold on;
title Connections;
grid on;
plot([Q(:, 1).'; D(:, 1).'], [Q(:, 2).'; D(:, 2).'], '-', 'Color', [0.7 0.7 0.7]);
plot(sensors(:, 1), sensors(:, 2), 'o', 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b');
axis equal;
xlim([0 1]);
ylim([0 1]);
hold off;

