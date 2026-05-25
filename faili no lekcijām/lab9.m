% MATLAB programmas kods diskrētai faktorizācijas metodei
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
a = 0;
b = 1;
aa = 0;
bb = -1;
N = 8;
h = (b-a)/N;
% alpha = 1/h^2;   %bus vektori, atkarigi no n
% gamma = 1/h^2;
% beta = 2/h^2;
x = a:h:b;
xv = (x(1:end-1)+x(2:end))/2;
xv = xv(:); %garums 8
r = ones(N,1);

p = zeros(N,1);

for i=1:N
    p(i) = exp(xv(i)-1);
end


% r(1)=-aa*p(1)/h^2;

r(N-1) = r(N-2)-bb*p(N)/h^2;
r = r(:)


alpha = zeros(N-1,1);
alpha(1) = 0;
for i=2:N-1
    alpha(i) = p(i)/h^2;
end

beta = zeros(N-1,1);
for i=1:N-1
    beta(i) = (p(i+1)+p(i))/h^2;
end

gamma = zeros(N,1);
for i=1:N-1
    gamma(i) = p(i+1)/h^2;
end
gamma(N,1)=0;

U = zeros(N-1,1);
A = zeros(N-1,1);
B = zeros(N-1,1);

A(1,1) = gamma(1)/beta(1)
B(1,1) = -r(1)/beta(1)
for n=2:N-1
    A(n,1) = -gamma(n)/(alpha(n)*A(n-1,1)-beta(n))
    B(n,1) = (r(n)-alpha(n)*B(n-1,1))/(alpha(n)*A(n-1,1)-beta(n))
end
A(N-1,1)=0;
U(N-1,1) = B(N-1,1);
for n=N-2:-1:1
    U(n,1) = A(n,1)*U(n+1,1) + B(n,1);
end

figure(1)
hold on
xx = a:0.01:b;
plot(xx,-xx.*exp(1-xx),'-k','linewidth',1.5)
plot(x,[0; U; -1],'--o','color',[0.8500 0.3250 0.0980],'linewidth',2)  
axis on
grid on
box on
xlabel('$x$')
ylabel('$u(x)$')
legend('Anal\={\i}tiskais atrisin\={a}jums','Skaitliskais atrisin\={a}jums')
set(legend,'location','northeast')
%axis([a b -2 2])
exportgraphics(gcf,'Lekcija9_Att1.png','Resolution',300)