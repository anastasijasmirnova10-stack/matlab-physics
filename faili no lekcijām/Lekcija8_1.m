% MATLAB programmas kods atvasinājuma aproksimācijai ar galigām diferencēm
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
a = 0; 
b = 1;
N = 10;
h = (b-a)/N;
x = a:h:b;
x = x(:); % x pārveršam par kolonnas vektoru
u = sin(x);
up = cos(x);

% 1. un 2. formula:
%D = [-eye(N,N) zeros(N,1)];
%D = D + [zeros(N,1) eye(N,N)];
D = sparse(1:N, 1:N, -1, N, N+1) + sparse(1:N, 2:N+1, 1, N, N+1);
D = D/h;     % m-cas D izmērs ir N x(N+1)
du = D*u;

figure(1)
hold on
plot(x,up,'-o','color',[0 0.4470 0.7410],'linewidth',1.5)
plot(x(1:N),du,'--s','color',[0.8500 0.3250 0.0980],'linewidth',2)
axis on
grid on
box on
xlabel('$x$')
ylabel('$u''(x)$')
legend('Anal\={\i}tiskais atvasin\={a}jums','Skaitliskais atvasin\={a}jums')
set(legend,'location','southwest')
%exportgraphics(gcf,'Attelojumi/Lekcija8_Att1.png','Resolution',300)

figure(2)
hold on
plot(x,up,'-o','color',[0 0.4470 0.7410],'linewidth',1.5)
plot(x(2:N+1),du,'--s','color',[0.8500 0.3250 0.0980],'linewidth',2)
axis on
grid on
box on
xlabel('$x$')
ylabel('$u''(x)$')
legend('Anal\={\i}tiskais atvasin\={a}jums','Skaitliskais atvasin\={a}jums')
set(legend,'location','southwest')
%exportgraphics(gcf,'Attelojumi/Lekcija8_Att2.png','Resolution',300)

% 3.formula:
%D = [-eye(N-1,N-1) zeros(N-1,2)];     % (-1)*E pievieno 2 nulles kolonnas pa labi
%D = D + [zeros(N-1,2) eye(N-1,N-1)];  % E pieveino 2 nulles kolonnas pa kreisi
D = sparse(1:N-1, 1:N-1, -1, N-1, N+1) + sparse(1:N-1, 3:N+1,  1, N-1, N+1);
D = D/(2*h); 
du = D*u;   % matricas D izmērs:(N-1)x(N+1)

figure(3)
hold on
plot(x,up,'-o','color',[0 0.4470 0.7410],'markersize', 4,'linewidth',1.5)
plot(x(2:N),du,'--s','color',[0.8500 0.3250 0.0980],'markersize', 4,'linewidth',2)
axis on
grid on
box on
xlabel('$x$')
ylabel('$u''(x)$')
legend('Anal\={\i}tiskais atvasin\={a}jums','Skaitliskais atvasin\={a}jums')
set(legend,'location','southwest')
%exportgraphics(gcf,'Attelojumi/Lekcija8_Att3.png','Resolution',300)

% 4. formula 
upp = -sin(x);
%D = [eye(N-1,N-1) zeros(N-1,2)];                      % E pievieno 2 nulles kolonnas pa labi
%D = D - 2*[zeros(N-1,1) eye(N-1,N-1) zeros(N-1,1)];   % pievieno nulles kolonnu pa kreisi un vienu pa labi
%D = D + [zeros(N-1,2) eye(N-1,N-1)];                  % E pievieno 2 nulles kolonnas pa kreisi

D = sparse(1:N-1, 1:N-1,  1,  N-1, N+1) + sparse(1:N-1, 2:N,   -2,  N-1, N+1) + sparse(1:N-1, 3:N+1,  1,  N-1, N+1);
D = D/(h*h);
du = D*u;  % matricas D izmērs: (N-1)x(N+1)

figure(4)
hold on
plot(x,upp,'-o','color',[0 0.4470 0.7410],'markersize', 4,'linewidth',1.5)
plot(x(2:N),du,'--s','color',[0.8500 0.3250 0.0980],'markersize', 4,'linewidth',2)
axis on
grid on
box on
xlabel('$x$')
ylabel('$u''''(x)$')
legend('Anal\={\i}tiskais atvasin\={a}jums','Skaitliskais atvasin\={a}jums')
set(legend,'location','southwest')
%exportgraphics(gcf,'Attelojumi/Lekcija8_Att4.png','Resolution',300)