
% Robežproblēma: t^2*y'' + t*y' - y = 1; y(1) = alpha; y(2) = beta
% dots: alpha = 0.1 , beta = 0; t ∈ [1,2]

clc; clear; close all;
set(0,'DefaultAxesFontSize',14);
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');
set(groot,'DefaultAxesToolbarVisible','off');

% Robežproblēmas parametri :
a = 1; 
b = 2;
alpha = 0.1;
beta = 0;

% Skaitliskās metodes parametri :
tau = 0.01;             % manuāli izvēlēts solis, lai sasniegtu precizitāti < 1e-10
N = floor((b - a)/tau);
t = a:tau:b;

% Piešaudes metodes parametri:
v0 = 0;                 % sākotnējais pieņēmums y'(1)
kluda = 1e+15;
Tol = 1e-12;
iter = 0;
iter_max = 1000;

% RK4 koeficienti (Butčera tabula):
A = [0,      0,    0,    0;
     1/3,    0,    0,    0;
     -1/3,   1,    0,    0;    
     1,      -1,   1,    0];
B = [1/8, 3/8, 3/8, 1/8];      
C = [0; 1/3; 2/3; 1]; 

% Funkcija 1. Košī problēmai : y'' = f(t, y, y')
f = @(t,y1,y2) (1 + y1 - t*y2)/t^2;

% Funkcija 2. Košī problēmai [z1 = dy/dv un z2 = dy'/dv]
g = @(t,z1,z2) (z1 - t*z2)/t^2;

% Piešaudes metodes algoritms :
while kluda > Tol
    iter = iter + 1;
    
    % Divu Košī problēmu sākuma nosacījumi:
    w = [alpha; 0];     % y(1)=alpha, y'(1)=0
    z = [0; 1];         % y(1)=0, y'(1)=1
    W = zeros(2, N+1);
    Z = zeros(2, N+1);
    W(:,1) = w;
    Z(:,1) = z;
        
    % RK4 abām Košī problēmām :
    for n = 1:N
        tn = t(n);
            
        % 1. Košī problēma :
        k1_w = [w(2); f(tn, w(1), w(2))];
        k2_w = [w(2) + tau*A(2,1)*k1_w(2);
               f(tn + C(2)*tau, w(1) + tau*A(2,1)*k1_w(1), w(2) + tau*A(2,1)*k1_w(2))];
        k3_w = [w(2) + tau*(A(3,1)*k1_w(2) + A(3,2)*k2_w(2));
               f(tn + C(3)*tau, w(1) + tau*(A(3,1)*k1_w(1) + A(3,2)*k2_w(1)), w(2) + tau*(A(3,1)*k1_w(2) + A(3,2)*k2_w(2)))];
        k4_w = [w(2) + tau*(A(4,1)*k1_w(2) + A(4,2)*k2_w(2) + A(4,3)*k3_w(2));
               f(tn + C(4)*tau, w(1) + tau*(A(4,1)*k1_w(1) + A(4,2)*k2_w(1) + A(4,3)*k3_w(1)), w(2) + tau*(A(4,1)*k1_w(2) + A(4,2)*k2_w(2) + A(4,3)*k3_w(2)))];
            
        w = w + tau * ([k1_w k2_w k3_w k4_w] * B');
        W(:, n+1) = w;
            
        % 2. Košī problēma :
        k1_z = [z(2); g(tn, z(1), z(2))];
        k2_z = [z(2) + tau*A(2,1)*k1_z(2);
               g(tn + C(2)*tau, z(1) + tau*A(2,1)*k1_z(1), z(2) + tau*A(2,1)*k1_z(2))];
        k3_z = [z(2) + tau*(A(3,1)*k1_z(2) + A(3,2)*k2_z(2));
               g(tn + C(3)*tau, z(1) + tau*(A(3,1)*k1_z(1) + A(3,2)*k2_z(1)), z(2) + tau*(A(3,1)*k1_z(2) + A(3,2)*k2_z(2)))];
        k4_z = [z(2) + tau*(A(4,1)*k1_z(2) + A(4,2)*k2_z(2) + A(4,3)*k3_z(2));
               g(tn + C(4)*tau, z(1) + tau*(A(4,1)*k1_z(1) + A(4,2)*k2_z(1) + A(4,3)*k3_z(1)), z(2) + tau*(A(4,1)*k1_z(2) + A(4,2)*k2_z(2) + A(4,3)*k3_z(2)))];
            
        z = z + tau * (B(1)*k1_z + B(2)*k2_z + B(3)*k3_z + B(4)*k4_z);
        Z(:, n+1) = z;
    end
        
    % aprēķinam jauno v vērtību (Ņūtona metode) :
    if abs(Z(1, end)) > 1e-12
        v = v0 - (W(1, end) + v0 * Z(1, end) - beta) / Z(1, end);
    else
        error('Dalīšana ar nulli!');
    end
        
    kluda = abs(v - v0);
    v0 = v;
        
    if iter > iter_max
        error('Sasniegts maksimālais iterāciju skaits!')
    end
end
display(iter)

y = W(1,:) + v0 * Z(1,:);
% analītiskais risinājums:
tt = a:tau:b;
yy = (-2*alpha + 4*beta + 2)/6 * tt + (4*alpha - 2*beta + 2)/3 ./ tt - 1;
    
% novērtē kļūdu:
max_kluda = max(abs(y - yy));
fprintf('Pie soļa garuma τ = %.4f\n', tau);
fprintf('Maksimālā kļūda : %.2e\n', max_kluda);
    
figure(1)
plot(tt, yy, '-k', 'LineWidth', 1.5)
hold on;
plot(t, y, '--r', 'LineWidth', 2.5)
axis on;
grid on;
box on;
axis([a b+0.05 -0.04 0.11]);
xlabel('$t$');
ylabel('$y(t)$');
legend('Anal\={\i}tiskais atrisin\={a}jums','Skaitliskais atrisin\={a}jums', 'Location', 'northeast');
set(gcf, 'Position', [100, 100, 1000, 600]);
exportgraphics(gcf,'B4.png','Resolution',300);