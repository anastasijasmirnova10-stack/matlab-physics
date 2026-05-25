%% SVV ar Kranka-Nikolsones algoritmu un atklāto Eilera metodi
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

a = 0; b = 1; 
T = 20;
Nx = 10;
Nt = 40;
h = (b-a)/Nx;  % h = 1/Nx = 0.1
tau = T/Nt;    % tau = 0.5
t = 0:tau:T;
x = a:h:b;
x = x(:);
t = t(:); 

% Matrica M izmērs: (Nx-1) x (Nx-1)
e = ones(Nx-1,1);
M = spdiags([e -2*e e], -1:1, Nx-1, Nx-1) / h^2;

% Sākuma nosacījums
u0 = zeros(Nx-1, 1);

% Atrisināšana ar atklāto Eilera metodi
u_euler = zeros(Nx-1, Nt+1);
u_euler(:,1) = u0;

for n = 1:Nt
    t_n = (n-1)*tau;
    % Robežnosacījumi: u(0,t)=0, u(1,t)=sin(t)
    f = zeros(Nx-1, 1);
    f(end) = sin(t_n)/h^2;  % No robežnosacījuma u(1,t)=sin(t)
    
    u_euler(:,n+1) = u_euler(:,n) + tau*(M*u_euler(:,n) + f);
end

% Atrisināšana ar Kranka-Nikolsones metodi
u_cn = zeros(Nx-1, Nt+1);
u_cn(:,1) = u0;

I = speye(Nx-1);

for n = 1:Nt
    t_n = (n-1)*tau;
    t_n1 = n*tau;
    
    % Robežnosacījumi:
    f_n = zeros(Nx-1, 1);
    f_n(end) = sin(t_n)/h^2;
    
    f_n1 = zeros(Nx-1, 1);
    f_n1(end) = sin(t_n1)/h^2;
    
    % Vidējā vērtība f:
    f_avg = (f_n + f_n1)/2;
    
    % Kranka-Nikolsones metode:
    A = I - tau/2 * M;
    b_vec = (I + tau/2 * M) * u_cn(:,n) + tau * f_avg;
    
    u_cn(:,n+1) = A \ b_vec;
end


%% Rekonstruējam u no v
u_from_v_euler = zeros(Nx+1, Nt+1);
u_from_v_cn = zeros(Nx+1, Nt+1);

for n = 1:Nt+1
    t_val = (n-1)*tau;
    
    % Galvenā problēma
    u_euler_full(:,n) = [0; u_euler(:,n); sin(t_val)];
    u_cn_full(:,n) = [0; u_cn(:,n); sin(t_val)];
    
    % Reducētā problēma
    u_from_v_euler(:,n) = [0; v_euler(:,n); 0] + x * sin(t_val);
    u_from_v_cn(:,n) = [0; v_cn(:,n); 0] + x * sin(t_val);
end

%% Vizualizācija
figure(1)
subplot(2,2,1)
surf(t, x, u_euler_full)
title('Eilera metode')
xlabel('t')
ylabel('x')
zlabel('u(x,t)')

subplot(2,2,2)
surf(t, x, u_cn_full)
title('Kranka–Nikolsones')
xlabel('t')
ylabel('x')
zlabel('u(x,t)')
