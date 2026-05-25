% MATLAB programmas kods diskrētai faktorizācijas metodei
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
a = 0;
b = 1; % intervals [a, b]
N = 8; % rezga punkti n pieder no 1 lidz N-1
alpha = 0; % robeznosacijumi u_0 veertiba
beta = -1; % robenisacijumi u_N vertiba
a_0 = 1; % Dirihle robeznosacijumi tapec, nolasa no dota
b_0 = 1; % Dirihle robeznosacijumi tapec, nolasa no dota
h = (b-a)/N; % solis
% zinam, ka Lu=r(x), un Lu=(p(x)u')'-q(x)u
% dotais piemers ir (e^(x-1)u')'=1
% tatad p(x)=e^(x-1); q(x)=0 un r(x)=1
p = @(x) exp(x-1);
% robezprob. var parakstit ari ka p(x)u''+p'(x)u'-q(x)u=r(x)
%dpdx = @(x) exp(x-1); % p'(x)
x = a:h:b;
x = x(:);
% pie dota uzd dif shemas nepieciesams zinat x_(n + 1/2)
xx = 0.5*(x(1:end-1)+x(2:end)); % vektors no x(1/2), x(3/2), ..., x(15/2), ...
pp = p(xx); % p vertibas sajos xx punktos
% diferencu forma alpha_n *u_n-1 - beta_n *u_n + gamma_n *u_n+1 = f_n
% var parakstit ka Mu=r, kur M ir trisdiagonala matrica (alpha beta gamma)
% M var parrakstit ka M = 1/h^2 * (matric kur uz diagonales ir kkas no p rekinats)
alpha_n = pp(1:N-1)/h^2;
alpha_n(1) = 0; 
beta_n = (pp(2:N) + pp(1:N-1))/h^2;
gamma_n = pp(2:N)/h^2;
gamma_n(N) = 0;

r = 0*x(2:N) + 1; % pie u_1 lidz u_8,r = 1
% ir dotsa ka visur vertiba ir viens, bet r vektrora pirma un pedeja
% vertiba ir r(x_1)-alpha*p_0.5/a_0*h^2 un r(x_N-1)-beta*p_N-0.5/b_0*h^2
r(N-1) = 1 - beta*pp(N)/h^2;
r = r(:)
U = zeros(N-1,1);
A = zeros(N-1,1);
B = zeros(N-1,1);
A(1,1) = gamma_n(1)/beta_n(1);
B(1,1) = -r(1)/beta_n(1);
for n=2:N-1
    A(n,1) = -gamma_n(n)/(alpha_n(n)*A(n-1,1)-beta_n(n))
    B(n,1) = (r(n)-alpha_n(n)*B(n-1,1))/(alpha_n(n)*A(n-1,1)-beta_n(n))
end
A(N-1,1) = 0;
U(N-1,1) = B(N-1,1);
for n=N-2:-1:1
    U(n,1) = A(n,1)*U(n+1,1) + B(n,1);
end
figure(1)
hold on
xxx = a:0.01:b;
plot(xxx,-xxx.*exp(1-xxx),'-k','linewidth',1.5) % analitiskias
plot(x,[0; U; -1],'--o','color',[0.8500 0.3250 0.0980],'linewidth',2)
axis on
grid on
box on
xlabel('$x$')
ylabel('$u(x)$')
legend('Anal\={\i}tiskais atrisin\={a}jums','Skaitliskais atrisin\={a}jums')
set(legend,'location','northeast')
axis([a b -1.1 0.1]);
exportgraphics(gcf,'Lekcija9_Att2.png','Resolution',300)