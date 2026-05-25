function [x, t, u] = D1_atr(D, Nx, Nt, T)
    % parametri:
    a = 0; b = 1;
    h = (b-a)/Nx;     % telpiskais solis
    tau = T/Nt;       % laika solis
    
    x = (0:Nx)'*h;    % pilnais režģis
    t = (0:tau:T);    % laika režģis

    % konstruē matricu M sistēmai du/dt = M*u
    e = ones(Nx-1,1);
    M = spdiags([e -2*e e], -1:1, Nx-1, Nx-1);
    M = D*M/h^2;

    % punktā x=1 ir Neimaņa robežnosacījums: u_x(1,t)=0
    M(end,end) = -2*D/h^2;  
    M(end,end-1) = 2*D/h^2; 

    u = zeros(Nx+1, Nt+1);     % matrica, kurā glabājas atrisinājums u(x_i,t_n)
    u(:,1) = sin(9*pi/2*x)';   % sākuma nosacījums uz visa režģa
    u(1,1) = 0;                % Dirihlē RN: u(0,t)=0
    u_0 = u(2:Nx,1);           % sākuma vektors

    %% Kranka-Nikolsona metode
    I = speye(Nx-1);
    A = I - tau/2*M;
    B = I + tau/2*M;
    
    for n = 1:Nt
        u_n = A \ (B*u_0);
        
        % saglabā atrisinājumu nākamajā laika solī:
        u(1, n+1) = 0;               % Dirihlē: u(0,t)=0
        u(2:Nx, n+1) = u_n;          % iekšējie punkti
        u(Nx+1, n+1) = u(Nx, n+1);   % Neimaņa: u_x(1,t)=0

        u_0 = u_n;
    end
end