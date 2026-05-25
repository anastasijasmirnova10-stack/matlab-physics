clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

a = 0; b = 1;      % definētais intervāls
u_0 = 0; u_N = -1; % robežnosacījumi
N1 = 7;            % prasīts intervālu skaits
x1 = a:(b-a)/N1:b;
U_pilna1 = atrisinat_robezproblemu(N1, a, b, u_0, u_N);

xx = a:0.01:b;
u_anal = (-xx) .* exp(1-xx);

%% 1. ATTĒLS: risinājumu salīdzinājums
figure(1)
set(gcf,'Position',[100 100 650 500]);
hold on;
plot(xx, u_anal,'-', 'color', 'k','linewidth', 1.6);
plot(x1, U_pilna1,'o--','color','r','linewidth', 2, 'MarkerSize', 6);
axis on;
grid on;
box on;
xlabel('$x$');
ylabel('$u(x)$');
legend('Anal\={\i}tiskais atrisin\={a}jums','Skaitliskais atrisin\={a}jums');
set(legend,'location','northeast');
axis([a b -1.1 0.1]);
set(gcf,'PaperPosition',[0 0 12 8]);
exportgraphics(gcf,'C2_Att1.png','Resolution',300);

%% 2. ATTĒLS: konverģences analīze
N_v = [4, 8, 16, 32, 64, 128, 256];
h_v = zeros(size(N_v));
err = zeros(size(N_v));

for k = 1:length(N_v)
    Nk = N_v(k);
    hk = (b-a)/Nk;
    h_v(k) = hk;
    xk = a:hk:b;
    Uk = atrisinat_robezproblemu(Nk, a, b, u_0, u_N);
    err_k = max(abs(Uk - (-xk') .* exp(1-xk')));
    err(k) = err_k;
end

figure(2)
set(gcf,'Position',[100 100 700 500]);
% zīmē 2. kārtas līniju salīdzinājumam, jo aproksimācijas kārta ir 2
loglog(h_v, 0.1*h_v.^2, '--', 'color', 'b', 'LineWidth', 2); 
hold on;
loglog(h_v, err, '*-', 'color', 'r', 'LineWidth', 2, 'MarkerSize', 6);
grid on;
xlabel('$h$');
ylabel('Kļūda');
legend('Līnija ar virziena koeficientu 2','Maksimālā kļūda', 'Location', 'northwest');
set(gcf,'PaperPosition',[0 0 12 8]);
exportgraphics(gcf,'C2_Att2.png','Resolution',300);

%% Funkcija, kas atrisina doto robežproblēmu:
function U_pilna = atrisinat_robezproblemu(N, a, b, u_0, u_N)
    h = (b-a)/N;    % režģa solis
    x = a:h:b;
    x = x(:);
    x_p = (x(1:end-1) + x(2:end))/2;  % puspunkti x_{n+1/2}
    x_p = x_p(:);   % garums N

    %% Lu = r(x) un Lu = (p(x)u')'- q(x)u
    % mūsu gadījumā: p(x)=e^(x-1); q(x)=0 un r(x)=1
    p = zeros(N,1);
    for i=1:N
        p(i) = exp(x_p(i) - 1);   % p vērtība puspunktos x_{n+1/2}
    end

    r = ones(N-1,1);                % r(x)=1 TIKAI iekšējos punktos (n=1,...,N-1)
    r(1) = r(1) - u_0*p(1)/h^2;     % kreisais RN
    r(N-1) = r(N-1) - u_N*p(N)/h^2; % labais RN
    r = r(:);

    %% Diferenču shēma formai:
    % ( p_{n+1/2}(u_{n+1}-u_n) - p_{n-1/2}(u_n-u_{n-1}) ) / h^2 = 1,
    % kas dod trīsdiagonālu sistēmu: alpha(n) * u_n-1 - beta(n) * u_n + gamma(n) * u_n+1 = r_n

    % a,b un g ir vektori atkarīgi no n, bet gadījumā u(x) = sin(2*pi*x) tie būs fiksēti
    alpha = zeros(N-1,1);
    alpha(1) = 0; 
    for i=2:N-1
        alpha(i) = p(i)/h^2;
    end

    gamma = zeros(N-1,1);
    for i=1:N-2
        gamma(i) = p(i+1)/h^2;
    end
    gamma(N-1,1)= 0;

    beta = zeros(N-1,1);
    for i=1:N-1
        beta(i) = (p(i+1) + p(i))/h^2;
    end

    %% faktorizācijas metode:
    A = zeros(N-1, 1);  
    B = zeros(N-1, 1);  
    U = zeros(N-1, 1);  % atrisinājums iekšējos p-tos

    A(1,1) = gamma(1)/beta(1);
    B(1,1) = -r(1)/beta(1);
    for n=2:N-1
        saucejs = alpha(n)*A(n-1,1) - beta(n);
        A(n,1) = -gamma(n)/saucejs;
        B(n,1) = (r(n) - alpha(n)*B(n-1,1))/saucejs;
    end

    A(N-1,1) = 0;
    U(N-1,1) = B(N-1,1);  % apgriezta substitūcija
    for n=N-2:-1:1
        U(n,1) = A(n,1)*U(n+1,1) + B(n,1);
    end
    % pievieno galapunktus atrisinājuma vektoram :
    U_pilna = [u_0; U; u_N];
end