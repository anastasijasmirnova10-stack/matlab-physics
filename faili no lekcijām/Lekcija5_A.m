% MATLAB programmas kods: RK metožu absolūtās stabilitātes apgabali 
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
figure(1)
[x,y] = meshgrid(-3:0.01:1,-2:0.01:2);
z = x + 1i*y;
R = 1+z;
Rabs = abs(R);
contour(x,y,Rabs,[1 1],'-k','linewidth',2)
axis equal
grid on
box on
axis([-2.5 0.5 -1.5 1.5])
xlabel('$\mathrm{Re}(z)$')
ylabel('$\mathrm{Im}(z)$')