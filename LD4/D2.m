%% Skaitliskās metodes konverģence ar sakarību tau = 0.2h
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

% parametri:
a = 0; b = 1;
D = 0.1;
T = 0.2;

% režģu skaitļi telpā (jāpalielinā skaits, lai redzētu konverģenci):
Nx_vektors = [5, 10, 20, 40, 80, 160, 320, 640, 1280]; 
N = length(Nx_vektors);

kluda_max = zeros(N, 1);
kluda_L2  = zeros(N, 1);
h_vektors   = zeros(N, 1);

for idk = 1:N
    Nx = Nx_vektors(idk);
    h = (b-a)/Nx;
    tau = 0.2*h;      % dotā sakarība
    Nt = ceil(T/tau); % laika soļu skaits (noapaļo uz augšu)
    tau = T/Nt;       % ar šo panācam precizitāti tieši līdz T
    
    % skaitliskais atrisinājums no D.1. uzdevuma, bet ar t=T
    [x, t, u] = D1_atr(D, Nx, Nt, T);
    u_skaitliskais = u(:, end);
    
    % analītiskais atrisinājums tajā pašā režģī t = T
    omega = 9*pi/2;
    u_analitiskais = sin(omega*x)*exp(-D*T*omega^2);
    u_analitiskais(1) = 0;      % Dirihlē RN
    
    kluda = u_skaitliskais - u_analitiskais;
    kluda_max(idk) = max(abs(kluda));         % maksimuma norma
    kluda_L2(idk) = sqrt(h * sum(kluda.^2));  % režģa funkcijas 2-norma
    h_vektors(idk) = h;
end

%% Konverģences grafiks:
figure('Position', [100, 100, 800, 600])
loglog(h_vektors, kluda_max, 'bo-', 'LineWidth', 2, 'MarkerSize', 8)
hold on
loglog(h_vektors, kluda_L2, 'rs-', 'LineWidth', 2, 'MarkerSize', 8)
% līnijas ar virziena koeficientiem 1 un 2 salīdzinājumam :
loglog(h_vektors, 10*h_vektors, 'k--', 'LineWidth', 1.5)    
loglog(h_vektors, 10*h_vektors.^2, 'k-.', 'LineWidth', 1.5) 
xlabel('$h$', 'FontSize', 16)
ylabel('Kļūda', 'FontSize', 16)
legend({'Maksimuma norma', '2-norma', '$O(h)$', '$O(h^2)$'}, ...
    'Location', 'Southeast', 'FontSize', 14)
title('Kranka-Nikolsones metodes konverģence ar sakarību: tau = 0.2h', 'FontSize', 14)
grid on
exportgraphics(gcf,'D2.png','Resolution',300)