
% Nelineāra diferenciālvienādojumu sistēma :
% dx/dt = μ*(1 - y²)*x - y
% dy/dt = x
% kur μ = -0.4, t ∈ [0,100]

clc; close all; clearvars;
set(0,'DefaultAxesFontSize',14);
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultAxesToolbarVisible','off');

% Sistēmas parametri un sākuma nosacījumi :
mi = -0.4;
T = 100;
C = abs(mi);   % ir dots, ka C = |μ|
x_0 = 0.1;
y_0 = 0.1;

% Jakobi matrica p-tā p = (0,0): 
% J(p) = [[μ, -1], [1, 0]]
% izmanto : d/dt [x; y] = J [x; y]
J = [mi, -1; 1, 0];

% apskata 3 iespējamus gadījumus tau vērtībai :
% 1. gadījums: τ = 0.2(< C) -> |λ| < 1 => stabils
% 2. gadījums: τ = 0.4(= C) -> |λ| = 1 => kritisks (neitrāla stabilitāte)
% 3. gadījums: τ = 0.6(> C) -> |λ| > 1 => nestabils
% lietosim šādu apzīmējumu: 1 - stabils, 2 - kritisks, 3 - nestabils
tau_1 = 0.2;
tau_2 = 0.4;
tau_3 = 0.6;

% pārejas matricas R : R(τ) = I + τ*J
I = eye(2);
R_1 = I + tau_1*J;
R_2 = I + tau_2*J;
R_3 = I + tau_3*J;

% atrast m-cu R īpašvērtības ar funkciju eig :
eig_R_1 = eig(R_1);
eig_R_2 = eig(R_2);
eig_R_3 = eig(R_3);

fprintf('Īpašvērtību analīze : \n');
fprintf('τ = %.1f (< C):\n', tau_1);
fprintf('  λ₁ = %.6f + %.6fi -> |λ₁| = %.6f\n', real(eig_R_1(1)), imag(eig_R_1(1)), abs(eig_R_1(1)));
fprintf('  λ₂ = %.6f + %.6fi -> |λ₂| = %.6f\n', real(eig_R_1(2)), imag(eig_R_1(2)), abs(eig_R_1(2)));
fprintf('Abas īpašvērtības atrodas VIENĪBAS RIŅĶĪ, jo |λ₁,₂| < 1\n');
fprintf('=> ir absolūti STABILS\n\n');

fprintf('τ = %.1f (= C):\n', tau_2);
fprintf('  λ₁ = %.6f + %.6fi -> |λ₁| = %.6f\n', real(eig_R_2(1)), imag(eig_R_2(1)), abs(eig_R_2(1)));
fprintf('  λ₂ = %.6f + %.6fi -> |λ₂| = %.6f\n', real(eig_R_2(2)), imag(eig_R_2(2)), abs(eig_R_2(2)));
fprintf('Abas īpašvērtības atrodas UZ VIENĪBAS RIŅĶA, jo |λ₁,₂| = 1\n');
fprintf('=> ir KRITISKĀ vērtība\n\n');

fprintf('τ = %.1f (> C):\n', tau_3);
fprintf('  λ₁ = %.6f + %.6fi -> |λ₁| = %.6f\n', real(eig_R_3(1)), imag(eig_R_3(1)), abs(eig_R_3(1)));
fprintf('  λ₂ = %.6f + %.6fi -> |λ₂| = %.6f\n', real(eig_R_3(2)), imag(eig_R_3(2)), abs(eig_R_3(2)));
fprintf('Abas īpašvērtības atrodas ĀRPUS VIENĪBAS RIŅĶA, jo |λ₁,₂| > 1\n');
fprintf('=> NAV absolūti stabils\n\n');

N_1 = floor(T / tau_1);
N_2 = floor(T / tau_2);
N_3 = floor(T / tau_3);

% Nelineārā sistēma :
M1_1 = zeros(2, N_1 + 1);
M1_2 = zeros(2, N_2 + 1);
M1_3 = zeros(2, N_3 + 1);

M1_1(:, 1) = [x_0; y_0];
M1_2(:, 1) = [x_0; y_0];
M1_3(:, 1) = [x_0; y_0];

% aprēķina nelineāro dv-mu sistēmu ar Eilera metodi :
for n = 1:N_1
    x_t = M1_1(1, n);
    y_t = M1_1(2, n);
    x_n = x_t + tau_1*(mi*(1 - y_t^2)*x_t - y_t);
    y_n = y_t + tau_1*x_t;
    M1_1(:, n+1) = [x_n; y_n];
end

for n = 1:N_2
    x_t = M1_2(1, n);
    y_t = M1_2(2, n);
    x_n = x_t + tau_2*(mi*(1 - y_t^2)*x_t - y_t);
    y_n = y_t + tau_2*x_t;
    M1_2(:, n+1) = [x_n; y_n];
end

for n = 1:N_3
    x_t = M1_3(1, n);
    y_t = M1_3(2, n);
    x_n = x_t + tau_3*(mi*(1 - y_t^2)*x_t - y_t);
    y_n = y_t + tau_3*x_t;
    M1_3(:, n+1) = [x_n; y_n];
end

% Lineārā sistēma :
M2_1 = zeros(2, N_1 + 1);
M2_2 = zeros(2, N_2 + 1);
M2_3 = zeros(2, N_3 + 1);

M2_1(:, 1) = [x_0; y_0];
M2_2(:, 1) = [x_0; y_0];
M2_3(:, 1) = [x_0; y_0];

% aprēķina lineāro dv-mu sistēmu ar Eilera metodi :
for n = 1:N_1
    M2_1(:, n+1) = R_1 * M2_1(:, n);
end

for n = 1:N_2
    M2_2(:, n+1) = R_2 * M2_2(:, n);
end

for n = 1:N_3
    M2_3(:, n+1) = R_3 * M2_3(:, n);
end

% τ < C, τ = 0.2
figure(1)
plot(M2_1(1, :), M2_1(2, :), '--k', 'linewidth', 2);
hold on;
plot(M1_1(1, :), M1_1(2, :), '-r', 'linewidth', 1.5);
plot(x_0, y_0, 'ok', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
axis equal;
axis([-0.15 0.13 -0.13 0.18]);
grid on;
box on;
xlabel('$x$');
ylabel('$y$');
title(sprintf('stabils ($\\tau = %.1f < C = %.1f$)', tau_1, C));
legend('Line\={a}ra sist\={e}ma','Neline\={a}ra sist\={e}ma','S\={a}kuma punkts','Location','northwest');
set(gcf, 'Position', [100, 100, 1000, 600]);
exportgraphics(gcf,'B3_1.png','Resolution',300);

% τ = C, τ = 0.4
figure(2)
plot(M2_2(1, :), M2_2(2, :), '--k', 'linewidth', 2);
hold on;
plot(M1_2(1, :), M1_2(2, :), '-r', 'linewidth', 1.5);
plot(x_0, y_0, 'ok', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
axis equal;
axis([-0.21 0.21 -0.2 0.2]);
grid on;
box on;
xlabel('$x$');
ylabel('$y$');
title(sprintf('kritisks ($\\tau = %.1f = C = %.1f$)', tau_2, C));
legend('Line\={a}ra sist\={e}ma','Neline\={a}ra sist\={e}ma','S\={a}kuma punkts','Location','northeast');
set(gcf, 'Position', [100, 100, 1000, 600]);
exportgraphics(gcf,'B3_2.png','Resolution',300);

% τ > C, τ = 0.6
figure(3)
plot(M2_3(1, :), M2_3(2, :), '--k', 'linewidth', 2);
hold on;
plot(M1_3(1, :), M1_3(2, :), '-r', 'linewidth', 1.5);
plot(x_0, y_0, 'ok', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
grid on;
box on;
axis equal;
axis([-1, 1, -1, 1]);
xlabel('$x$');
ylabel('$y$');
title(sprintf('nestabils ($\\tau = %.1f > C = %.1f$)', tau_3, C));
legend('Line\={a}ra sist\={e}ma','Neline\={a}ra sist\={e}ma','S\={a}kuma punkts','Location','northwest');
set(gcf, 'Position', [100, 100, 1000, 600]);
exportgraphics(gcf,'B3_3.png','Resolution',300);