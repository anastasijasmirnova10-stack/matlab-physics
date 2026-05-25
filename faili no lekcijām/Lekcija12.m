% MATLAB programmas kods Puasona vienādojuma skaitliskai risināšanai
clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

% definē taisnstūrveida apgabalu: (x,y) ∈ Ω = (0; a) × (0; b)
a = 1;
b = 2;
Nx = 25;  % dalījumu skaits x virzienā
Ny = 40;
hx = a/Nx;
hy = b/Ny;
x = 0:hx:a;
y = 0:hy:b;
[X,Y] = meshgrid(x,y);
% iekšējo punktu (bez robežām) izvēle:
Xh = X(2:end-1,2:end-1);
Xh = Xh(:);
Yh = Y(2:end-1,2:end-1);
Yh = Yh(:);

% Laplasaa gadījumā: f = 0
f = zeros((Nx-1)*(Ny-1),1); 
% Robežfunkcijas g_i:
g1 = @(x) 0;                     % u(x,0)
g3 = @(x) sin(2*pi*x/a);         % u(x,b)
g2 = @(y) 0;                     % u(0,y)
g4 = @(y) sin(2*pi*y/b);         % u(a,y)

% izveido trīsdijagonālu matricu, kas atbilst 2. kārtas atvasinājumam pēc x
Dx = [zeros(Nx-2,1) eye(Nx-2,Nx-2); zeros(1,Nx-1)];
Dx = Dx + Dx' -2*eye(Nx-1,Nx-1);
Dx = Dx/hx^2;

Dy = [zeros(Ny-2,1) eye(Ny-2,Ny-2); zeros(1,Ny-1)];
Dy = Dy + Dy' -2*eye(Ny-1,Ny-1);
Dy = Dy/hy^2;

% Laplasa operators: 
Dxx = kron(Dx,eye(Ny-1,Ny-1));  % kron(A,B)izveido lielu matricu, kur katrs m-cas A elements * ar visu m-cu B
Dyy = kron(eye(Nx-1,Nx-1),Dy);
D = Dxx + Dyy;

F = f;   % F() = F() - robežvērtība / h^2;
%f(1:3:end) = v

for i=2:Nx-2
    F(i) = F(i) - g1(x(i+1))/hy^2; % apakšējā robeža  y=0 (g1)
end
for j=2:Ny-2
    ind = (j-1)*(Nx-1) + i;
    F(ind) = F(ind) - g2(y(i+1))/hx^2; % kreisā robeža  x=0 (g2)
end
for i=2:Nx-2
    ind = (Ny-2)*(Nx-1) + i;
    F(ind) = F(ind) - g3(x(i+1))/hy^2; % augšēja robeža  y=b (g3)
end
for j=2:Ny-2
    ind = (j-1)*(Nx-1) + (Nx-1);
    F(ind) = F(ind) - g4(y(j+1))/hx^2; % labā robeža x=a (g4)
end

u = D\F;
U = zeros(Ny+1, Nx+1);  % pilna m-ca kopā ar robežām
U(2:end-1,2:end-1) = reshape(u, Ny-1, Nx-1);  % tikai iekšējie punkti
U(1,:)= g1(x);     % y = 0
U(end,:)= g3(x);   % y = b
U(:,1)= g2(y)';    % x = 0
U(:,end)= g4(y)';  % x = a

figure(1)
mesh(X,Y,U)
shading flat
axis on
grid on
box on
colorbar
caxis([-1 1])
xlabel('$x$')
ylabel('$y$')
zlabel('$u(x,y)$')
axis([0 a 0 b -1 1])
exportgraphics(gcf,'Lekcija11_Att.png','Resolution',300)