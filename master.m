%% Setup
clearvars;
close all;

load("Aref.mat");

bench.p = 16;
bench.n = 256;
bench.q = 12;
bench.m = 864;
bench.sharp = 0.8 / bench.p;
bench.blurry = 2 / bench.p;

clinical.p = 64;
clinical.n = 4096;
clinical.q = 32;
clinical.m = 6144;
clinical.sharp = 0.75 / clinical.p;
clinical.blurry = 3 / clinical.p;

%% Making Q and D

[bench.Q, bench.D, bench.sensors] = make_Q_and_D(bench.m,bench.q);
[clinical.Q, clinical.D, clinical.sensors] = make_Q_and_D(clinical.m,clinical.q);
%%

%% Making P 

bench.P = zeros(bench.n, 2);
for i = 1:bench.p
    for j = 1:bench.p
        k = i + (j-1)*(bench.p);
        l = (j-0.5)/bench.p;
        r = 1- ((i - 0.5)/bench.p);
        bench.P(k, :) = [l, r];
    end
end

clinical.P = zeros(clinical.n, 2);
for i = 1:clinical.p
    for j = 1:clinical.p
        k = i + (j-1)*(clinical.p);
        l = (j-0.5)/clinical.p;
        r = 1- ((i - 0.5)/clinical.p);
        clinical.P(k, :) = [l, r];
    end
end

%%%
%% Making A

A = make_forward(bench.P, bench.Q, bench.D, bench.sharp);

fprintf("Norm of A and Aref after sorting: %.10f \n", norm(sort(A(:)) - sort(Aref.A(:))));

%% Sensors and Grid
hold on;
plot(bench.sensors(:, 1), bench.sensors(:, 2), 'o');

x = linspace(0, 1, bench.p + 1);
y = linspace(0, 1, bench.p + 1);

[X, Y] = meshgrid(x, y);

plot(X, Y, 'k', X', Y', 'k');
axis equal;
xlim([0 1]);
ylim([0 1]);
title('Sensors and Grid');
hold off;

figure;
hold on;
title Connections;
grid on;
plot([bench.Q(:, 1).'; bench.D(:, 1).'], [bench.Q(:, 2).'; bench.D(:, 2).'], '-', 'Color', [0.7 0.7 0.7]);
plot(bench.sensors(:, 1), bench.sensors(:, 2), 'o', 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b');
axis equal;
xlim([0 1]);
ylim([0 1]);
hold off;

%% Clinical Sharp

A_clinSharp = make_forward(clinical.P,clinical.Q,clinical.D,clinical.sharp);

figure();
sgtitle("Sharp Sensitivty Maps", 'FontSize', 16, 'FontWeight', 'bold');


subplot(2,2,1);
map = reshape(A_clinSharp(157,:),[clinical.p,clinical.p]);
imshow(map);
title("Diagonal Ray");

subplot(2,2,2);
map = reshape(A_clinSharp(2500,:),[clinical.p,clinical.p]);
imshow(map);
title("Corner Ray");

subplot(2,2,3);
map = reshape(A_clinSharp(4143,:),[clinical.p,clinical.p]);
imshow(map);
title("Center Ray");

subplot(2,2,4);
map = reshape(A_clinSharp(5000,:),[clinical.p,clinical.p]);
imshow(map);
title("Shallow Ray");

figure;
imshow(A_clinSharp' * 1);
title("Sharp Coverage Map");

%% Clinical Blurry

A_clinBlurry = make_forward(clinical.P,clinical.Q,clinical.D,clinical.blurry);

figure();
sgtitle("Blurry Sensitivty Maps", 'FontSize', 16, 'FontWeight', 'bold');


subplot(2,2,1);
map = reshape(A_clinBlurry(157,:),[clinical.p,clinical.p]);
imshow(map);
title("Diagonal Ray");

subplot(2,2,2);
map = reshape(A_clinBlurry(2500,:),[clinical.p,clinical.p]);
imshow(map);
title("Corner Ray");

subplot(2,2,3);
map = reshape(A_clinBlurry(4143,:),[clinical.p,clinical.p]);
imshow(map);
title("Center Ray");

subplot(2,2,4);
map = reshape(A_clinBlurry(5000,:),[clinical.p,clinical.p]);
imshow(map);
title("Shallow Ray");

figure;
imshow(A_clinBlurry' * 1);
title("Blurry Coverage Map");

%% Bench Sharp

A_benchSharp = make_forward(bench.P, bench.Q, bench.D, bench.sharp);

figure;
subplot(1,2,1);
hold on;
plot(A_benchSharp(:,136));
plot(A_benchSharp(:,1));
title("Sharp");
legend("Center Pixel", "Corner Pixel");
hold off;

cosTheta = (A_benchSharp * A_benchSharp') ./ (vecnorm(A_benchSharp,2,2) * (vecnorm(A_benchSharp,2,2)'));
meanCosSharp = mean(cosTheta(~eye(size(cosTheta))));
fprintf("Sharp mean cos(theta) = %.4f\n", meanCosSharp);

%% Bench Blurry

A_benchBlurry = make_forward(bench.P, bench.Q, bench.D, bench.blurry);

subplot(1,2,2);
hold on;
plot(A_benchBlurry(:,136));
plot(A_benchBlurry(:,1));
title("Blurry");
legend("Center Pixel", "Corner Pixel");
hold off;

cosTheta = (A_benchBlurry * A_benchBlurry') ./ (vecnorm(A_benchBlurry,2,2) * (vecnorm(A_benchBlurry,2,2)'));
meanCosBlurry = mean(cosTheta(~eye(size(cosTheta))));
fprintf("Blurry mean cos(theta) = %.4f\n", meanCosBlurry);

%% Phantom Comparison

X0_bench = make_phantom(bench.p,"shepp");
X0_clinical = make_phantom(clinical.p,"shepp");

figure;
subplot(1,2,1);
imshow(X0_bench);
title("Bench (p = 16)");

subplot(1,2,2);
imshow(X0_clinical);
title("Clinical (p = 64)");