% MATLAB programmas kods nelineārai piešaudes metodei
% Robežproblēma: $t^2y'' + ty' - y = 1$; $y(1)=\alpha$; $y(2)=\beta$;
% $\alpha = 0.1$; $\beta = 0$
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
% Robežproblēmas parametri
a = ...
...
...
...
% Skaitliskās metodes parametri
N = 100;
tau = ...
t = ...
% Piešaudes metodes parametri
v0 = 0;
Error = 1e+15;
Tol = 1e-6;
Iter = 0;
Iter_max = 1000;
% Piešaudes metodes algoritms
while Error > Tol   
    Iter = Iter + 1;    
    % Divu Košī problēmu sākuma nosacījumi
    w = ...
    z = ...
    W = zeros(2,N+1);
    W(:,1) = ...    
    Z = ...
    Z(:,1) = ...    
    % Eilera metode
    for n=1:N   
        w = w + ...
        z = z + ...
        W(:,n+1) = w;
        Z(:,n+1) = z;
    end
    % Aprēķinam jauno v vērtību
    if abs(z(1)) > 1e-12
        v = v0 + ...
    else
        display('Dalisana ar nulli!')
        return;
    end
    % Kļūdas aprēķināšana
    Error = abs(v0 - v);
    v0 = v; 
    if Iter > Iter_max
        display('Maksimalais iteraciju skaits sasniegts!!!')
        return;
    end  
end
display(Iter)
% Analītiskā un skaitliskā atrisinājuma attēlojums
figure(1)
tt = a:0.01:b;
yy = (-2*alpha+4*beta+2)/6*tt + (4*alpha-2*beta+2)/3./tt - 1;
plot(tt,yy,'--r','linewidth',5)
hold on
y = W(1,:);
plot(t,y,'-k','linewidth',2)
axis on
grid on
box on
axis([a b -0.04 0.1])
xlabel('$t$')
ylabel('$y(t)$')
legend('Anal\={\i}tiskais atrisin\={a}jums','Skaitliskais atrisin\={a}jums')
set(legend,'location','northeast')