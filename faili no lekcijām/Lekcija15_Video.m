% MATLAB programmas kods video izveidošanai
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
V = VideoWriter('Pulss.avi');
V.Quality = 100;
V.FrameRate = 10; 
open(V);
T = 5;
c = 0.8;
Nt = 150;
tau = T/Nt;
t = 0:tau:T;
Nx = 200;
a = -1;
b = 5;
h = (b-a)/Nx;
x = a:h:b;
for n=1:Nt+1    
    f = 0.8*exp(-5*(x-c*t(n)).^2);
    if mod(n,1) == 0
        figure(1)
        plot(x,f,'-k','linewidth',3)
        grid on
        axis on
        box on
        axis([a b 0 1])
        xlabel('$x$')
        ylabel('$f(x,t)$')
        title(['t = ', num2str(t(n),'%2.3f')])
        drawnow;
        frame = getframe(gcf);
        writeVideo(V,frame);
    end
end
close(V);