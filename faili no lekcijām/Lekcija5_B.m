% MATLAB programmas kods: daudzslāņu metožu absolūtās stabilitātes apgabali 
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
figure(1)
hold on
theta = 0:0.01:2*pi;
zeta = exp(1i*theta);
rho = zeta - 1;
sigma = 1;
z = rho./sigma;
plot(real(z),imag(z),'-k','linewidth',2)
axis equal
grid on
box on
axis([-2.5 0.5 -1.5 1.5])
xlabel('$\mathrm{Re}(z)$')
ylabel('$\mathrm{Im}(z)$')