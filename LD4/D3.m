%% Stīgas svārstību vienādojuma jaukta veida problēma: u_t = u_xx
% izmantojot Verleta metodi
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex');
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

% parametri:
a = 0; b = 1;
T = 2;             % t pieder intervālam (0; 2]
Nx = 50;
h  = (b-a)/Nx;     % režģa solim jābūt h < 0.1 : h=1/20=0.05
tau = 0.8*h;       % Verleta metode ir stabila, ja tau <= h
Nt  = ceil(T/tau);
tau = T/Nt;        % precīzs laika solis

x = linspace(a, b, Nx+1)'; % pilnais režģis (kolonna)
t = linspace(0, T, Nt+1)'; % laika režģis (kolonna)

x_int = x(2:end-1);        % iekšējie punkti
N_int = length(x_int);     % iekšējo punktu skaits = Nx-1

% konstruē matricu M (tikai iekšējiem punktiem):
e = ones(N_int,1);
M = spdiags([e -2*e e], -1:1, N_int, N_int);
M = M/h^2;

f = zeros(N_int,1);     % vektors f rodas no robežnosacījumiem
f(1) = 1/h^2;           % u(0,t) = 1
% pēdējais elements f(end) = 0, jo u(1,t) = 0

% sākuma nosacījumi (tikai iekšējiem punktiem):
u0_int = 1 - x_int;       % u(x,0) = 1-x 
v0_int = sin(3*pi*x_int); % u_t(x,0) = sin(3πx)

%% Verleta metode
% matrica U glabās risinājumu (arī uz robežām)
U = zeros(Nx+1, Nt+1);
U(:,1) = 1 - x;        % SN: u(x,0) = 1-x visiem x
% RN visiem laika momentiem:
U(1,:) = 1;            % u(0,t) = 1
U(end,:) = 0;          % u(1,t) = 0

% Verleta metode tikai iekšējiem punktiem:
% sākotnējās vērtības:
u_ieprieks = u0_int;         % u^{n-1}
u = u0_int;                  % u^{n} 
% 1. laika solis (t = tau):
u_nakamais = u + tau*v0_int + (tau^2/2)*(M*u + f);
U(2:end-1, 2) = u_nakamais;        % saglabā 1. soli

u_ieprieks = u;
u = u_nakamais;

for n = 2:Nt
    u_nakamais = 2*u - u_ieprieks + tau^2*(M*u + f);
    U(2:end-1, n+1) = u_nakamais;  % saglabā atrisinājumu
    
    u_ieprieks = u;
    u = u_nakamais;
end

%% Video izveide:
V = VideoWriter('D3.avi');
V.Quality   = 100;
V.FrameRate = 20;
open(V);

figure('Position', [100 100 800 600])
for n = 1:Nt+1
    plot(x, U(:, n), '-b', 'LineWidth', 2.5);
    grid on
    axis on
    box on
    axis([a b -0.5 1.5])
    xlabel('$x$')
    ylabel('$u(x,t)$')
    title(['t = ', num2str(t(n),'%4.2f')]);
    drawnow;
    frame = getframe(gcf);
    writeVideo(V, frame);
end

close(V);