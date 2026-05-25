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

n = 2;
m = 1;
lambda = -n^2*pi^2/a^2 - m^2*pi^2/b^2;        % λ = -π^2(n^2/a^2 + m^2/b^2)
f = lambda*(sin(n*pi*Xh/a).*sin(m*pi*Yh/b));  % Δu = f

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
u = D\f;  % jeb D*u = f

% salīdzina skaitlisko risinājumu ar analītisko:
u_anal = f/lambda;
kluda = max(abs(u - u_anal));
display(kluda)

% pievieno nulles robežnosacījumus ap iekšējo risinājumu:
U = [zeros(1,Nx+1); ...      % augšējais robežnosacījums u(x,b)= 0
    [zeros(Ny-1,1)...        % kolonna ar nullēm: u(0,y) = 0
    reshape(u,Ny-1,Nx-1)...  % pārvērš vektoru u par matricu izmērā (Ny-1)x(Nx-1) 
    zeros(Ny-1,1)];...       % kolonna ar nullēm: u(a,y)= 0
    zeros(1,Nx+1)];          % rinda ar nullēm: u(x,0)= 0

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
%exportgraphics(gcf,'Lekcija11_Att.png','Resolution',300)