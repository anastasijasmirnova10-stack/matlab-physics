
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14);
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

% Runges-Kutas metožu absolūtās stabilitātes apgabalu robežlīnijas
figure(1)
[x,y] = meshgrid(-3:0.01:1,-3:0.01:3);  % veido p-tu režģi kompleksā plaknē stabilitātes apgabala zīmēšanai

% RK1:
z = x + 1i*y;  % veido kompleksos skaitļus, lai zimētu kompleksā plaknē
R = 1 + z;
R_abs = abs(R);

% RK2:
R2 = 1 + z + 1/2*z.^2;
R2_abs = abs(R2);

% RK3:
R3 = 1 + z + 1/2*z.^2 + 1/6*z.^3;
R3_abs = abs(R3);

% RK4:
R4 = 1 + z + 1/2*z.^2 + 1/6*z.^3 + 1/24*z.^4;
R4_abs = abs(R4);

% attēlo |R(z)| = 1 kontūras dažādām RK metodēm:
contour(x,y,R_abs,[1 1],'-k','linewidth',2); 
hold on;
contour(x,y,R2_abs,[1 1],'--r','linewidth',2);
hold on;
contour(x,y,R3_abs,[1 1],'-.b','linewidth',2);
hold on;
contour(x,y,R4_abs,[1 1],':g','linewidth',2);
axis equal;
grid on;
box on;
axis([-5 1.2 -3 3.2]);
xlabel('$\mathrm{Re}(z)$');
ylabel('$\mathrm{Im}(z)$');
legend('RK1','RK2','RK3','RK4');
set(legend,'location','northwest');
set(gcf, 'Position', [100, 100, 1000, 600]);
exportgraphics(gcf,'B1_1.png','Resolution',300);


% Ādamsa-Bašforta metožu absolūtās stabilitātes apgabalu robežlīnijas
figure(2)
hold on;

theta = 0:0.01:2*pi;
zeta = exp(1i*theta);

% raksturīgais polinoms: 
% pi(zeta) = rho(zeta) - z*sigma(zeta) = 0  =>  z = rho(zeta)/sigma(zeta)

% AB1:
rho = zeta - 1;
sigma = 1;
z = rho./sigma;

% AB2:
rho_2 = zeta.^2 - zeta;
sigma_2 = -1/2 + 3/2*zeta;
z_2 = rho_2./sigma_2;

% AB3:
rho_3 = zeta.^3 - zeta.^2;
sigma_3 = 5/12 - 16/12*zeta + 23/12*zeta.^2;
z_3 = rho_3./sigma_3;

plot(real(z),imag(z),'-k','linewidth',2);
plot(real(z_2),imag(z_2),'--r','linewidth',2);
plot(real(z_3),imag(z_3),'-.b','linewidth',2);
axis equal;
grid on;
box on;
axis([-2.5 0.6 -1.5 1.6]);
xlabel('$\mathrm{Re}(z)$');
ylabel('$\mathrm{Im}(z)$');
legend('AB1','AB2','AB3');
set(legend,'location','northwest');
set(gcf, 'Position', [100, 100, 1000, 600]);
exportgraphics(gcf,'B1_2.png','Resolution',300);