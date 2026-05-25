% Laplasa vienādojuma Dirihlē robežproblēma ar galīgo atšķirību metodi

Nx = 24; Ny = 24;         % režģa parametri
a = 1; b = 1;             % apgabala izmēri
hx = a/Nx; hy = b/Ny;     % soļa izmēri
x = linspace(0, a, Nx+1); % režģa punkti
y = linspace(0, b, Ny+1);
[X, Y] = meshgrid(x, y);

%% Analītiskais atrisinājums:
u_anal = zeros(Nx+1, Ny+1);
for i = 1:Nx+1
    for j = 1:Ny+1
        % partikulārais atrisinājums:
        u_p = -11/(2*pi^2) * sin(3*pi*x(i)) * sin(pi*y(j));
        
        % 1. problēma: apakšējais un augšējais RN
        u_1 = 0;
        for n = 1:50  % pietiekami daudz
            C_n = (4*(cos(n*pi)-1)) / ((n*pi)^3 * sinh(n*pi));
            u_1 = u_1 + C_n * sin(n*pi*x(i)) * sinh(n*pi*(1-y(j)));
        end
        
        % 2. problēma: kreisais un labais RN  
        u_2 = sinh(5*pi*(1-x(i))) / sinh(5*pi) * sin(5*pi*y(j));
        
        u_anal(i,j) = u_p + u_1 + u_2;      
    end
end

%% Skaitliskais atrisinājums:
N = (Nx-1)*(Ny-1); % nezināmo skaits
A = sparse(N, N);  % pagaidam tukša koeficientu m-ca Laplasa operatoram
F = zeros(N, 1);   % labās puses vektors

% M-cas A un vektora F aizpildīšana :
for i = 1:Nx-1
    for j = 1:Ny-1
        ind = (j-1)*(Nx-1) + i;  % 2D režģi pārveido par 1D vektoru
        A(ind, ind) = -2/hx^2 - 2/hy^2; 
        
        % blakus punkti x virzienā
        if i > 1
            A(ind, ind-1) = 1/hx^2;  % iekšējais punkts
        else
            F(ind) = F(ind) - sin(5*pi*y(j+1)) / hx^2; % uz kreisās robežas
            % tātad ja ir uz kreisās robežas, tad pārnes RN u(0,y) uz labo pusi
        end

        if i < Nx-1
            A(ind, ind+1) = 1/hx^2;
        else
            %F(idx) = F(idx) - 0 / hx^2; % uz labās robežas, bet ir 0, tāpēc komentēts
        end

        % blakus punkti y virzienā
        if j > 1
            A(ind, ind-(Nx-1)) = 1/hy^2; % iekšējais punkts
        else
            F(ind) = F(ind) - x(i+1)*(x(i+1)-1) / hy^2; % uz apakšējās robežas
        end

        if j < Ny-1
            A(ind, ind+(Nx-1)) = 1/hy^2; % augšā
        else
            %F(idx) = F(idx) - 0 / hy^2; % uz augšējās robežas, bet =0, tāpēc komentēts
        end

        % pievieno labo pusi:
        F(ind) = F(ind) + 55 * sin(3*pi*x(i+1)) * sin(pi*y(j+1));
    end
end

%% lineāro vienādojumu sistēmas atrisināšana:
u_ieks = A \ F;

% jāatgrižās atkal uz 2D režģi: 
u_sk = zeros(Nx+1, Ny+1);  % m-ca pilnam režģim
for i = 1:Nx-1
    for j = 1:Ny-1
        ind = (j-1)*(Nx-1) + i;
        u_sk(i+1, j+1) = u_ieks(ind);
    end
end

%% Robežnosacījumi
for i = 0:Nx
    u_sk(i+1, 1) = x(i+1)*(x(i+1)-1); % apakšējā mala: u(x,0)=x(x-1)
    u_sk(i+1, Ny+1) = 0;              % augšējā mala: u(x,1)=0
end

for j = 1:Ny-1
    u_sk(1, j+1) = sin(5*pi*y(j+1));  % kreisā mala: u(0,y)=sin(5πy)
    u_sk(Nx+1, j+1) = 0;              % labā mala: u(1,y)=0
end

% Stūru punkti (ņemam vidējo vērtību, jo tur vienlaicīgi ir 2 dažādi RN):
u_sk(1,1) = (u_sk(1,1) + u_sk(1,1)) / 2; % apakšējais kreisais
u_sk(1,Ny+1) = (u_sk(1,Ny+1) + 0) / 2;   % augšējais kreisais
u_sk(Nx+1,1) = (u_sk(Nx+1,1) + 0) / 2;   % apakšējais labais
u_sk(Nx+1,Ny+1) = 0;                     % augšējais labais

%% 1. attēls: Analītiskais atrisinājums
figure(1)
set(gcf,'Position',[100 100 700 500]);
mesh(X, Y, u_anal');
title('Analītiskais atrisinājums', 'FontSize', 12);
xlabel('x');
ylabel('y');
zlabel('u(x,y)');
grid on;
set(gcf,'PaperPosition',[0 0 12 8]);
exportgraphics(gcf, 'C3_Att1.png', 'Resolution', 300);

%% 2. attēls: Skaitliskais atrisinājums
figure(2)
set(gcf,'Position',[100 100 700 500]);
mesh(X, Y, u_sk');
title('Skaitliskais atrisinājums', 'FontSize', 12);
xlabel('x');
ylabel('y');
zlabel('u(x,y)');
grid on;
set(gcf,'PaperPosition',[0 0 12 8]);
exportgraphics(gcf, 'C3_Att2.png', 'Resolution', 300);