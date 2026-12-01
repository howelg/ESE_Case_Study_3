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

% % "Snapped" Spread
% for i = 1:bench.q
%     Q(i,1) = 2/16 + (i) / 16;
% end
% 
% % Even space going to the edge
% for i = 1:bench.q
%     Q(bench.q + i,2) = i / bench.q;
% end
% 
% %Based on midpoint pt1
% for i = 1:bench.q/2
%     Q(2*bench.q + i,1) = 1/16 + (i) / 16;
% end
% 
% %Based on midpoint pt2
% for i = 1:bench.q/2
%     Q(2*bench.q + bench.q/2 + i,1) = 8/16 + (i) / 16;
% end
% 
% % Even space going no edge
% for i = 1:bench.q
%     Q(3*bench.q + i,2) = (i+1) / (bench.q+2);
% end
% 
% 
% Q(bench.q+1:2*bench.q,1) = 1;
% Q(2*bench.q:3*bench.q,2) = 1;


sensors = zeros((bench.q)*4, 2);

for i = 1:bench.q/2
    sensors(i,1) = 1/bench.p + (i) / bench.p;
end

for i = 1:bench.q/2
    sensors(bench.q/2 + i,1) = 1/2 + (i) / bench.p;
end


for i = 1:bench.q/2
    sensors(bench.q + i,2) = 1/bench.p + (i) / bench.p;
end

for i = 1:bench.q/2
    sensors(bench.q + bench.q/2 + i,2) = 1/2 + (i) / bench.p;
end


for i = 1:bench.q/2
    sensors(2*bench.q + i,1) = 1/bench.p + (i) / bench.p;
end

for i = 1:bench.q/2
    sensors(2*bench.q + bench.q/2 + i,1) = 1/2 + (i) / bench.p;
end

for i = 1:bench.q/2
    sensors(3*bench.q + i,2) = 1/bench.p + (i) / bench.p;
end

for i = 1:bench.q/2
    sensors(3*bench.q + bench.q/2 + i,2) = 1/2 + (i) / bench.p;
end

sensors(bench.q+1:2*bench.q,1) = 1;
sensors(2*bench.q + 1:3*bench.q,2) = 1;

hold on;
plot(sensors(:, 1), sensors(:, 2), 'o');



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

% Create the 2D grid coordinates
[X, Y] = meshgrid(x, y);

% Plot the horizontal and vertical grid lines
plot(X, Y, 'k', X', Y', 'k');

% Adjust layout and labels
axis equal;
xlim([0 1]);
ylim([0 1]);
title('Potential Spacings');
xlabel('X');
ylabel('Y');
