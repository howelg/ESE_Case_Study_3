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

%% Making P 

k = (1:bench.n)';
i = mod(k-1, bench.p) + 1;
j = floor((k-1)/bench.p) + 1;
bench.P = [(j - 0.5)/bench.p, 1 - (i - 0.5)/bench.p];

k = (1:clinical.n)';
i = mod(k-1, clinical.p) + 1;
j = floor((k-1)/clinical.p) + 1;
clinical.P = [(j - 0.5)/clinical.p, 1 - (i - 0.5)/clinical.p];

%% Making A

A = make_forward(bench.P, bench.Q, bench.D, bench.sharp);

fprintf("Norm of A and Aref after sorting: %.10f \n", norm(sort(A(:)) - sort(Aref.A(:))));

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
imshow(reshape(A_clinSharp' * ones(clinical.m, 1), [clinical.p, clinical.p]), []);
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
imshow(reshape(A_clinBlurry' * ones(clinical.m, 1), [clinical.p, clinical.p]), []);
title("Blurry Coverage Map");
%% Calculations
A_benchSharp = make_forward(bench.P, bench.Q, bench.D, bench.sharp);
cosTheta = (A_benchSharp * A_benchSharp') ./ (vecnorm(A_benchSharp,2,2) * vecnorm(A_benchSharp,2,2)');
meanCosSharp = mean(cosTheta(~eye(size(cosTheta))));
fprintf("Sharp mean cos(theta) = %.4f\n", meanCosSharp);

A_benchBlurry = make_forward(bench.P, bench.Q, bench.D, bench.blurry);
cosTheta = (A_benchBlurry * A_benchBlurry') ./ (vecnorm(A_benchBlurry,2,2) * vecnorm(A_benchBlurry,2,2)');
meanCosBlurry = mean(cosTheta(~eye(size(cosTheta))));
fprintf("Blurry mean cos(theta) = %.4f\n", meanCosBlurry);

%% Blurry vs Sharp
figure;
t = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Sharp
ax1 = nexttile;
hold on;
plot(A_benchSharp(:,136), 'DisplayName', 'Center Pixel');
plot(A_benchSharp(:,1), 'DisplayName', 'Corner Pixel');
yline(meanCosSharp, '--k', 'LineWidth', 1.5, 'DisplayName', 'Mean cos(\theta)');
title(sprintf("Sharp (Mean cos(\\theta) = %.4f)", meanCosSharp));
hold off;

% Blurry
ax2 = nexttile;
hold on;
plot(A_benchBlurry(:,136));
plot(A_benchBlurry(:,1));
yline(meanCosBlurry, '--k', 'LineWidth', 1.5);
title(sprintf("Blurry (Mean cos(\\theta) = %.4f)", meanCosBlurry));
hold off;

lgd = legend(ax1, 'Orientation', 'horizontal');
lgd.Layout.Tile = 'south'; % Docks cleanly below the bottom plot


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

%% Part II Tests

% (i) and (ii)

X0_bench = make_phantom(bench.p,"shepp");
x = reshape(X0_bench, [], 1);

A = make_forward(bench.P,bench.Q,bench.D,bench.blurry);

lambda = 0.000001;
nu = 0.01;
[y, ~] = measure(A,x,nu);
xh = reg_recon(A,y,lambda);
x_pseudo = (A'*A) \ A'*y;


figure;
subplot(2,2,1);
imshow(reshape(x,[bench.p,bench.p]));
title("x");

subplot(2,2,2);
imshow(reshape(xh,[bench.p,bench.p]));
title("Small Lambda");

subplot(2,2,3);
imshow(reshape(x_pseudo,[bench.p,bench.p]));
title("Pseudoinverse");

subplot(2,2,4);
imshow(reshape((pinv(A)*y),[bench.p,bench.p]));
title("pinv");

% (iii)

lambda = 0.001;
A_dagger = (A' * A + lambda * eye(size(A, 2))) \ (A');
R = A_dagger * A;

j = randi([1, size(R,1)]);

figure;
subplot(1,2,1);
imshow(reshape((reg_recon(A, A(:,j), lambda)),[bench.p,bench.p]));
title("reg recon");

subplot(1,2,2);
imshow(reshape(R(:,j),[bench.p,bench.p]));
title("R");

% (v)

p = 32;
X0_bench = make_phantom(p,"shepp");
x = reshape(X0_bench, [], 1);

% Making P 

k = (1:p^2)';
i = mod(k-1, p) + 1;
j = floor((k-1)/p) + 1;
P = [(j - 0.5)/p, 1 - (i - 0.5)/p];

% Timing test

A = make_forward(P,bench.Q,bench.D,bench.blurry);

lambda = 0.000001;
nu = 0.01;
[y, ~] = measure(A,x,nu);

tic;
x = (pinv(A)*y);
time = toc;
fprintf("Time for pinv (p = 32): %.4f\n", time);

tic;
xh = reg_recon(A,y,lambda);
time = toc;
fprintf("Time for reg recon (p = 32): %.4f\n", time);

%% Experiments

X0_bench = make_phantom(bench.p, "shepp");

% E1

nu = 0;
x = reshape(X0_bench, [], 1);
A = make_forward(bench.P,bench.Q,bench.D,bench.blurry);
A_dagger = (A' * A) \ (A');

R = A_dagger * A;
xh = R * x;
rel_error = norm(xh-x)/norm(x);

max_err = max(abs(R-eye(size(R))), [], "all");
disp("Relative Error: " + rel_error + "\n Max Error: " + max_err);

A_sharp = make_forward(bench.P,bench.Q,bench.D,bench.sharp);
R_sharp = ((A_sharp' * A_sharp) \ A_sharp') * A_sharp;
rel_error_sharp = norm(R_sharp*x - x)/norm(x);
max_err_sharp = max(abs(R_sharp - eye(size(R_sharp))), [], "all");
fprintf("Sharp: Relative Error = %.3g, Max Error = %.3g\n", rel_error_sharp, max_err_sharp);

%E2
%REMEMBER TO ADD BAD FIG LATER
nus = [0.001, 0.01, 0.05];
Aloop = {A_benchSharp, A_benchBlurry};
   for o = 1:2
       A = Aloop{o};
       A_dagger = (A' * A) \ A';
    for i = 1:size(nus, 2)
        nu = nus(i);
        errors = zeros(20, 1);
        thumb_errors = zeros(20, 1);
        thumb_error_v = zeros(20,1);
        for j = 1:20
            [y,v] = measure(A,x,nu);
            xh = A_dagger*y;
            rel_error = norm(xh-x)/norm(x);
            errors(j) = rel_error;
            
            thumb_errors(j) = rms(v)*norm(A_dagger, 'fro');
            thumb_error_v(j) = norm(A_dagger * v);
        end
        avg_error = mean(errors); 
        avg_thumb_errors = mean(thumb_errors);
        avg_thumb_errors_v = mean(thumb_error_v);
        amplication_factor = avg_error/nu;
        fprintf(o+" nu = %g: avg relative error = %.4f, error/nu = %.2f\n", nu, avg_error, amplication_factor);
        disp("Ddifference between errors: " + (avg_thumb_errors)/avg_thumb_errors_v);
        
    end
   end


%is bad one
figure;
subplot(1,2,1);
imshow(X0_bench);
title("x bench");
subplot(1,2,2);
imshow(reshape(xh, [bench.p, bench.p]));
title("failed x");

% E3

nu = 0.01;
lambda = [0.001, 0.01, 0.1, 1, 10, 100, 1000];
loophelp = {bench.P,    bench.Q,    bench.D,    bench.sharp;           
            bench.P,    bench.Q,    bench.D,    bench.blurry;
            clinical.P, clinical.Q, clinical.D, clinical.sharp;
            clinical.P, clinical.Q, clinical.D, clinical.blurry};
for i = 1:4
    P = loophelp{i, 1};                                           
    Q = loophelp{i, 2};
    D = loophelp{i, 3};
    w = loophelp{i, 4};
    A = make_forward(P, Q, D, w);
    p = sqrt(size(A, 2));
    x = reshape(make_phantom(p, "shepp"), [], 1);                   
    total = zeros(1, 7);                                    
    errors = zeros(1,7);
    noise = zeros(1,7);
    res = zeros(1,7);
    v_norm = zeros(1,7);
    images = zeros(size(A, 2), 7);
    for k = 1:size(lambda, 2)                              
        xh = reg_recon(A, A*x, lambda(k));
        errors(k) = norm(xh-x)/norm(x);
        for j = 1:5
            [y,v] = measure(A, x, nu);
            xh = reg_recon(A, y, lambda(k));
            xn = reg_recon(A, v, lambda(k));                     
            total(k) = total(k) + norm(xh-x)/norm(x)/5;
            noise(k) = noise(k) + norm(xn)/norm(x)/5;             
            res(k) = res(k) + norm(A*xh - y)/5;
            v_norm(k) = v_norm(k) + norm(v)/5;
        end
        images(:, k) = xh;
    end
    [z, best] = min(total);
    ok = find(res < 1.05*v_norm);                                 
    if isempty(ok)
        ok = 1;
    end
    good = lambda(max(ok));                                           
    fprintf("case %d: best lambda = %g, discrepancy lambda = %g\n", i, lambda(best), good);

    % figs
    figure;                                                           
    semilogx(lambda, total, '-o', lambda, errors, '-s', lambda, noise, '-^');
    legend("total", "blur", "noise");
    xlabel("\lambda");  ylabel("relative error");
    title("case " + i);

    figure;                                                          
    subplot(1,3,1); imshow(reshape(images(:,1),    [p p])); title("too small");
    subplot(1,3,2); imshow(reshape(images(:,best), [p p])); title("about right");
    subplot(1,3,3); imshow(reshape(images(:,7),    [p p])); title("too large");
end

% E4
A = make_forward(clinical.P, clinical.Q, clinical.D, clinical.sharp);
p = clinical.p;
pixels = [32 + 31*p, 32, 1];
posnames = ["center", "mid-edge", "corner"];
lambdas = [0.1, 1, 10];
peak = zeros(3, 3);
spread = zeros(3, 3);
figure;
for i = 1:3
    for j = 1:3
        k = pixels(j);
        psf = reg_recon(A, full(A(:, k)), lambdas(i));
        peak(i, j) = psf(k);
        dist = sum((clinical.P - clinical.P(k, :)).^2, 2);
        spread(i, j) = p*sqrt(sum(dist .* psf.^2) / sum(psf.^2));

        subplot(3, 3, (i-1)*3 + j);
        imshow(reshape(psf, [p p]), []);
        title(sprintf("%s, \\lambda=%g\nR_{jj}=%.3f, \\rho=%.2f", posnames(j), lambdas(i), peak(i,j), spread(i,j)));
    end
end

disp("Peak R_jj (rows: lambda = 0.1, 1, 10; cols: center, mid-edge, corner)");
disp(peak);
disp("RMS spread rho in pixels");
disp(spread);

% E5

A = make_forward(clinical.P,clinical.Q,clinical.D,clinical.sharp);
x0 = reshape(make_phantom(clinical.p, "shepp"), [], 1);
nu = 0.01;
lambda = 1;
r = 3;
c = [0.7, 0.35];
x = add_anomaly(x0,c,r,0.1);
delta = x - x0;


[y, ~] = measure(A, x, nu);
xh = reg_recon(A,  y, lambda);
figure;
imshow(reshape(xh, [clinical.p clinical.p]), []);
title("Reconstruction with Anomaly")

n = size(A, 2);
M = A'*A + lambda * eye(n);


Rdelta = M \ (A' * (A*delta));
figure;
imshow(reshape(Rdelta, [clinical.p clinical.p]), []);
title("Anomaly")

lambdas = [0.1, 1, 10, 100, 1000];
detectability_data = zeros(5,3);

nu = 0.01;
nu_abs = nu * norm(A*x0) / sqrt(size(A,1));
for i = 1:5
    x = add_anomaly(x0,c,r,0.1);
    delta = x - x0;

    margin = 1;
    bigdisk = add_anomaly(zeros(n,1), c, r + margin, 1);
    bgmask = (bigdisk == 0);

    [CR, sig, CNR] = detectability(A, lambdas(i), delta, nu_abs, bgmask);
    detectability_data(i,:) = [CR, sig, CNR];
end
disp("CR, sigma_bg, CNR (rows: lambda = 0.1, 1, 10, 100, 1000)");
disp(detectability_data);

% E6

lambda = 10;
nu = 0.01;
rs = [1 2 3 5];
as = [0.05 0.1 0.2];
margin = 3;
n = clinical.n;
ws = [clinical.sharp, clinical.blurry];
wnames = ["sharp", "blurry"];

for w = 1:2
    A = make_forward(clinical.P, clinical.Q, clinical.D, ws(w));
    nu_abs = nu * norm(A*x0) / sqrt(size(A,1));
    CRt = zeros(4, 3);
    sigt = zeros(4, 3);
    CNRt = zeros(4, 3);

    for ir = 1:4
        bigdisk = add_anomaly(zeros(n,1), c, rs(ir) + margin, 1);
        bgmask = (bigdisk == 0);
        for ia = 1:3
            delta = add_anomaly(zeros(n,1), c, rs(ir), as(ia));
            rng(0);                                  % same noise for every call
            [CR, sig, CNR] = detectability(A, lambda, delta, nu_abs, bgmask);
            CRt(ir, ia) = CR;
            sigt(ir, ia) = sig;
            CNRt(ir, ia) = CNR;
        end
    end

    fprintf("\n%s w, lambda = %g\n", wnames(w), lambda);
    disp("CR (rows: r = 1,2,3,5; cols: a = 0.05,0.1,0.2)");   disp(CRt);
    disp("sigma_bg");                                          disp(sigt);
    disp("CNR");                                               disp(CNRt);

    for ir = 1:4
        ia = find(CNRt(ir, :) >= 4, 1);       % first (smallest) a that passes
        if isempty(ia)
            fprintf("  r = %d: no a reaches CNR >= 4\n", rs(ir));
        else
            fprintf("  r = %d: smallest passing a = %g (CNR = %.2f)\n", rs(ir), as(ia), CNRt(ir, ia));
        end
    end
end

%% D2

A = make_forward(clinical.P,clinical.Q,clinical.D,clinical.sharp);
m = size(A, 1);
n = size(A, 2);
p = clinical.p;
q = clinical.q;
lambda = 1;

% M1

fs = [0, 0.25, 0.5, 0.75, 0.9];
rng(0);

figure;
for i = 1:5
    f = fs(i);

    keep = rand(m, 1) >= f;
    AK = A(keep, :);

    G = AK' * AK;
    Z = (G + lambda*eye(n)) \ G;
    recoverabilty_map1 = diag(Z);

    subplot(1, 5, i);
    imshow(reshape(recoverabilty_map1, [p, p]), [0 1]);
    title("f = " + f);

    fprintf("f = %.1f: kept %d of %d, mean = %.3f, min = %.3f\n", f, sum(keep), m, mean(recoverabilty_map1), min(recoverabilty_map1));
end

% Assign Sides to Detectors (Same looping as in make Q and D)
side = zeros(4*q, 1);
for edge = 1:4
    side((edge-1)*q + 1 : edge*q) = edge;
end

ia = zeros(m, 1);
ib = zeros(m, 1);
row = 1;
for edge_i = 1:3
    for i = 1:q
        index_i = (edge_i - 1)*q + i;
        for edge_j = (edge_i + 1):4
            for j = 1:q
                index_j = (edge_j - 1)*q + j;
                ia(row) = index_i;
                ib(row) = index_j;
                row = row + 1;
            end
        end
    end
end

bottom = 1;
right = 2;
top = 3;
left = 4;

% M2

M2.lost = (side(ia) == top) | (side(ib) == top);
M2.keep = ~M2.lost;
fprintf("lost %d of %d measurements\n", sum(M2.lost), m);

M2.AK = A(M2.keep, :);
M2.G = full(M2.AK' * M2.AK);
M2.Z = (M2.G + lambda*eye(n)) \ M2.G;
M2.recoverabilty_map = diag(M2.Z);

fprintf("mean = %.3f, min = %.3f\n", mean(M2.recoverabilty_map), min(M2.recoverabilty_map));

% M3



M3.lost = (side(ia) == top) | (side(ib) == top) | (side(ia) == right) | (side(ib) == right);
M3.keep = ~M3.lost;
fprintf("lost %d of %d measurements\n", sum(M3.lost), m);

M3.AK = A(M3.keep, :);
M3.G = full(M3.AK' * M3.AK);
M3.Z = (M3.G + lambda*eye(n)) \ M3.G;
M3.recoverabilty_map = diag(M3.Z);

fprintf("mean = %.3f, min = %.3f\n", mean(M3.recoverabilty_map), min(M3.recoverabilty_map));

%% E7

nu = 0.01;
lambda = 1;

% Full scanner (baseline)
F.AK = A;
F.G = full(F.AK' * F.AK);
F.Z = (F.G + lambda*eye(n)) \ F.G;
F.recoverabilty_map = diag(F.Z);

% |K| and relative error
x = reshape(make_phantom(p, "shepp"), [], 1);

errF = 0;
errM2 = 0;
errM3 = 0;
for d = 1:5
    [y, ~] = measure(F.AK, x, nu);
    xh = reg_recon(F.AK, y, lambda);
    errF = errF + norm(xh - x)/norm(x)/5;

    [y, ~] = measure(M2.AK, x, nu);
    xh = reg_recon(M2.AK, y, lambda);
    errM2 = errM2 + norm(xh - x)/norm(x)/5;

    [y, ~] = measure(M3.AK, x, nu);
    xh = reg_recon(M3.AK, y, lambda);
    errM3 = errM3 + norm(xh - x)/norm(x)/5;
end

fprintf("Full: |K| = %d, relative error = %.4f\n", size(F.AK, 1), errF);
fprintf("M2:   |K| = %d, relative error = %.4f\n", size(M2.AK, 1), errM2);
fprintf("M3:   |K| = %d, relative error = %.4f\n", size(M3.AK, 1), errM3);

% Recoverability maps on a common scale
figure;
tl = tiledlayout(1, 3);

nexttile;
imshow(reshape(F.recoverabilty_map, [p, p]), [0 1]);
title("Full scanner");

nexttile;
imshow(reshape(M2.recoverabilty_map, [p, p]), [0 1]);
title("M2: top blocked");

nexttile;
imshow(reshape(M3.recoverabilty_map, [p, p]), [0 1]);
title("M3: bottom + left only");

cb = colorbar;
cb.Layout.Tile = 'east';

% PSFs: one pixel near the blocked (top) side, one on the opposite side
k_top = 4 + (32-1)*p;
k_bottom = 61 + (32-1)*p;

figure;
subplot(2,2,1);
imshow(reshape(F.Z(:, k_top), [p, p]), [0 1]);
title("near top, full");

subplot(2,2,2);
imshow(reshape(M2.Z(:, k_top), [p, p]), [0 1]);
title("near top, M2");

subplot(2,2,3);
imshow(reshape(F.Z(:, k_bottom), [p, p]), [0 1]);
title("near bottom, full");

subplot(2,2,4);
imshow(reshape(M2.Z(:, k_bottom), [p, p]), [0 1]);
title("near bottom, M2");

fprintf("R_jj near top:    full = %.3f, M2 = %.3f\n", F.Z(k_top, k_top), M2.Z(k_top, k_top));
fprintf("R_jj near bottom: full = %.3f, M2 = %.3f\n", F.Z(k_bottom, k_bottom), M2.Z(k_bottom, k_bottom));

% M2 at lambda = 10: anomaly near top (blocked), middle, bottom (opposite)
lam2 = 10;
r = 3;
a = 0.1;
margin = 3;
ypos = [0.9, 0.5, 0.1];
Mmat = M2.G + lam2*eye(n);

figure;
nu_abs = nu * norm(M2.AK * x) / sqrt(size(M2.AK, 1));
for t = 1:3
    c = [0.5, ypos(t)];
    delta = add_anomaly(zeros(n,1), c, r, a);
    bigdisk = add_anomaly(zeros(n,1), c, r + margin, 1);
    bgmask = (bigdisk == 0);

    rng(0);
    [CR, sig, CNR] = detectability(M2.AK, lam2, delta, nu_abs, bgmask);
    fprintf("y = %.1f: CR = %.3f, sigma_bg = %.4g, CNR = %.2f\n", ypos(t), CR, sig, CNR);

    Rdelta = Mmat \ (M2.AK' * (M2.AK * delta));
    subplot(1,3,t);
    imshow(reshape(Rdelta, [p, p]), [0 a]);
    title(sprintf("y = %.1f, CR = %.2f, CNR = %.1f", ypos(t), CR, CNR));
end

%% E8

nu = 0.01;
lambda = 1;
fs = [0, 0.25, 0.5, 0.75, 0.9];
x = reshape(make_phantom(p, "shepp"), [], 1);
rng(1);

% M1: error vs |K|
sizeK = zeros(1, 5);
errM1 = zeros(1, 5);
for i = 1:5
    for d = 1:3
        keep = rand(m, 1) >= fs(i);
        AK = A(keep, :);
        [y, ~] = measure(AK, x, nu);
        xh = reg_recon(AK, y, lambda);
        errM1(i) = errM1(i) + norm(xh - x)/norm(x)/3;
        sizeK(i) = sizeK(i) + sum(keep)/3;
    end
    fprintf("M1, f = %.2f: |K| = %.0f, relative error = %.4f\n", fs(i), sizeK(i), errM1(i));
end

% M2
errM2 = 0;
for d = 1:3
    [y, ~] = measure(M2.AK, x, nu);
    xh = reg_recon(M2.AK, y, lambda);
    errM2 = errM2 + norm(xh - x)/norm(x)/3;
end
sizeM2 = size(M2.AK, 1);
fprintf("M2: |K| = %d, relative error = %.4f\n", sizeM2, errM2);

figure;
hold on;
plot(sizeK, errM1, '-o');
plot(sizeM2, errM2, 'rs', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
xline(n, '--k');
xlabel("|K|");
ylabel("relative error");
legend("M1 random dropout", "M2 top blocked", "|K| = n");
hold off;

% M1 at f = 0.5 (close |K| as M2): recoverability map
rng(2);
keep = rand(m, 1) >= 0.5;
Mh.AK = A(keep, :);
Mh.G = full(Mh.AK' * Mh.AK);
Mh.Z = (Mh.G + lambda*eye(n)) \ Mh.G;
Mh.map = diag(Mh.Z);

figure;
tl = tiledlayout(1, 2);
nexttile;
imshow(reshape(Mh.map, [p, p]), [0 1]);
title("M1, f = 0.5");
nexttile;
imshow(reshape(M2.recoverabilty_map, [p, p]), [0 1]);
title("M2: top blocked");
cb = colorbar;
cb.Layout.Tile = 'east';

% Overlaps of the kept rows
C1 = full(Mh.AK * Mh.AK');
nrm1 = sqrt(diag(C1));
C1 = C1 ./ (nrm1 * nrm1');

C2 = full(M2.AK * M2.AK');
nrm2 = sqrt(diag(C2));
C2 = C2 ./ (nrm2 * nrm2');

fprintf("mean off-diagonal cosine: M1 = %.4f, M2 = %.4f\n", ...
    mean(C1(~eye(size(C1)))), mean(C2(~eye(size(C2)))));

figure;
subplot(1,2,1);
imshow(C1, [0 1]);
title("Overlaps, M1 f = 0.5");
subplot(1,2,2);
imshow(C2, [0 1]);
title("Overlaps, M2");

%% Simple Strategies

nscan = 20;
m = 150;
J = zeros(nscan, 3);
meancos = zeros(nscan, 3);

for seed = 1:nscan
    D = make_scanner(seed);
    A = D.A;
    M = size(A, 1);
    n = size(A, 2);

    % Random
    rng(seed);
    [~, order] = sort(rand(M, 1));
    S1 = order(1:m);

    % Strongest
    rowsum = A * ones(n, 1);
    [~, order] = sort(rowsum, 'descend');
    S2 = order(1:m);

    % Evenly spaced 
    S3 = round(linspace(1, M, m))';

    J(seed, 1) = score_design(D, S1);
    J(seed, 2) = score_design(D, S2);
    J(seed, 3) = score_design(D, S3);

    % diagnostic: mean overlap (cosine) between the chosen rows
    chosen = {S1, S2, S3};
    for s = 1:3
        As = full(A(chosen{s}, :));
        C = As * As';
        nrm = sqrt(diag(C));
        nrm(nrm == 0) = 1;                  % avoid dividing by zero for empty rows
        C = C ./ (nrm * nrm');
        meancos(seed, s) = mean(C(~eye(m)));
    end
end

names = {"Random", "Strongest", "Evenly Spaced"};
for s = 1:3
    fprintf("%s: mean J = %.2f, worst J = %.2f, best J = %.2f, mean cosine = %.3f\n", ...
        names{s}, mean(J(:, s)), min(J(:, s)), max(J(:, s)), mean(meancos(:, s)));
end

% Plot the score distributions
figure;
plot(1:nscan, J(:, 1), '-o', 1:nscan, J(:, 2), '-s', 1:nscan, J(:, 3), '-^');
xlabel("scanner (seed)");
ylabel("J (% error reduction vs random)");
legend("Random", "Strongest", "Evenly Spaced");
yline(0, '--k');

figure;
for s = 1:3
    subplot(1, 3, s);
    histogram(J(:, s));
    xlabel("J");
    ylabel("number of scanners");
    title(names{s});
end

% Sensitivity maps chosen by one failing strategy (strongest) on one scanner
D = make_scanner(1);
A = D.A;
p = D.p;
n = size(A, 2);
M = size(A, 1);
rowsum = A * ones(n, 1);
[~, order] = sort(rowsum, 'descend');
S2 = order(1:m);

figure;
for t = 1:6
    subplot(2, 3, t);
    imshow(reshape(full(A(S2(t), :)), [p p]), []);
    title("Strongest row " + t);
end

% Coverage (sum of the chosen rows' maps) for all three strategies
rng(1);
[~, order] = sort(rand(M, 1));
S1 = order(1:m);
S3 = round(linspace(1, M, m))';

figure;
subplot(1, 3, 1);
imshow(reshape(full(sum(A(S1, :), 1)), [p p]), []);
title("Random");
subplot(1, 3, 2);
imshow(reshape(full(sum(A(S2, :), 1)), [p p]), []);
title("Strongest");
subplot(1, 3, 3);
imshow(reshape(full(sum(A(S3, :), 1)), [p p]), []);
title("Evenly spaced");

%% Our Design

% Evaluation

nscan = 20;
m = 150;
lambda = 0.1;
names = {"Random", "Strongest", "Evenly Spaced", "Our design"};

Jall = zeros(nscan, 4);
meancosall = zeros(nscan, 4);
meanrec = zeros(nscan, 4);
minrec = zeros(nscan, 4);
tdesign = zeros(nscan, 1);
Sall = cell(nscan, 4);

for seed = 1:nscan
    D = make_scanner(seed);
    A = D.A;
    M = size(A, 1);
    n = size(A, 2);
    
    % Random
    rng(seed);
    [~, order] = sort(rand(M, 1));
    S1 = order(1:m);

    % Strongest
    rowsum = A * ones(n, 1);
    [~, order] = sort(rowsum, 'descend');
    S2 = order(1:m);

    % Evenly spaced
    S3 = round(linspace(1, M, m))';

    tic;
    S4 = choose_measurements(A, m);
    tdesign(seed) = toc;

    sets = {S1, S2, S3, S4};
    for s = 1:4
        S = sets{s};
        Sall{seed, s} = S;
        Jall(seed, s) = score_design(D, S);

        AK = full(A(S, :));

        % overlap between the chosen rows
        C = AK * AK';
        nrm = sqrt(diag(C));
        nrm(nrm == 0) = 1;
        C = C ./ (nrm * nrm');
        meancosall(seed, s) = mean(C(~eye(m)));

        % recoverability of the chosen rows
        G = AK' * AK;
        Z = (G + lambda*eye(n)) \ G;
        rec = diag(Z);
        meanrec(seed, s) = mean(rec);
        minrec(seed, s) = min(rec);
    end

    fprintf("seed %2d (w = %.2f): J = %7.2f %7.2f %7.2f %7.2f\n", seed, D.w, Jall(seed, :));
end

fprintf("\nlargest time for choose_measurements: %.2f s\n", max(tdesign));

for s = 1:4
    fprintf("%-14s mean J = %6.2f, worst J = %6.2f, mean cos = %.3f, mean diag(R_K) = %.3f, mean min diag(R_K) = %.3f\n", ...
        names{s}, mean(Jall(:, s)), min(Jall(:, s)), mean(meancosall(:, s)), mean(meanrec(:, s)), mean(minrec(:, s)));
end

% score per scanner
figure;
plot(1:nscan, Jall(:, 1), '-o', 1:nscan, Jall(:, 2), '-s', 1:nscan, Jall(:, 3), '-^', 1:nscan, Jall(:, 4), '-d');
xlabel("scanner (seed)");
ylabel("J (% error reduction vs random)");
legend(names);
yline(0, '--k');

% coverage and recoverability for the worst scanner for our design
[~, sw] = min(Jall(:, 4));
D = make_scanner(sw);
A = D.A;
p = D.p;
n = size(A, 2);

figure;
for s = 1:4
    AK = full(A(Sall{sw, s}, :));
    cov = ones(1, m) * (AK.^2);
    G = AK' * AK;
    Z = (G + lambda*eye(n)) \ G;

    subplot(2, 4, s);
    imshow(reshape(cov, [p p]), []);
    title(names{s} + " coverage");

    subplot(2, 4, 4 + s);
    imshow(reshape(diag(Z), [p p]), [0 1]);
    title(names{s} + " diag(R_K)");
end
sgtitle("Worst scanner for our design: seed " + sw);

%% Publish and Get Figures

% publish('master.m', 'pdf');
% 
% root = fileparts(mfilename('fullpath'));
% saveAllFigures(fullfile(root, 'Figures'));

%% Q1
nu = 0.01;
lams = [0.1, 1, 10, 100];
nd = 3;
A_model = make_forward(clinical.P, clinical.Q, clinical.D, clinical.sharp);
A_true = make_forward(clinical.P, clinical.Q, clinical.D, 1.3*clinical.sharp);
xq = reshape(make_phantom(clinical.p, "shepp"), [], 1);
err_same = zeros(1, 4);
err_mis = zeros(1, 4);
res_same = zeros(1, 4);
res_mis = zeros(1, 4);
vn_same = zeros(1, 4);
vn_mis = zeros(1, 4);
rng(0);
for k = 1:4
    for d = 1:nd
        [y1, v1] = measure(A_model, xq, nu);   % data from the same A we invert
        [y2, v2] = measure(A_true, xq, nu);    % data from the wider A
        xh1 = reg_recon(A_model, y1, lams(k));
        xh2 = reg_recon(A_model, y2, lams(k));
        err_same(k) = err_same(k) + norm(xh1 - xq)/norm(xq)/nd;
        err_mis(k) = err_mis(k) + norm(xh2 - xq)/norm(xq)/nd;
        res_same(k) = res_same(k) + norm(A_model*xh1 - y1)/nd;
        res_mis(k) = res_mis(k) + norm(A_model*xh2 - y2)/nd;
        vn_same(k) = vn_same(k) + norm(v1)/nd;
        vn_mis(k) = vn_mis(k) + norm(v2)/nd;
    end
end
fprintf("\n%-8s | %-22s | %-22s\n", "", "data from w", "data from 1.3w");
fprintf("%-8s | %-10s %-11s | %-10s %-11s\n", "lambda", "error", "resid/|v|", "error", "resid/|v|");

% images at lambda = 10
[y2, ~] = measure(A_true, xq, nu);
xh_mis = reg_recon(A_model, y2, 10);
[y1, ~] = measure(A_model, xq, nu);
xh_same = reg_recon(A_model, y1, 10);
figure;
subplot(1,3,1); imshow(reshape(xq, [clinical.p clinical.p])); title("x");
subplot(1,3,2); imshow(reshape(xh_same, [clinical.p clinical.p]), []); title("same A");
subplot(1,3,3); imshow(reshape(xh_mis, [clinical.p clinical.p]), []); title("true w 30% larger");