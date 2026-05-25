clc
close all
clearvars
set(0,'DefaultAxesFontSize',14)
set(groot,'DefaultAxesTickLabelInterpreter','latex'); 
set(groot,'DefaultTextInterpreter','latex');
set(groot,'DefaultLegendInterpreter','latex');

% ir dots:
a = 0; 
b = 1;
h = 1/16;
N = (b-a)/h;
x = a:h:b;
x = x(:);             
u = x.^2 .* sin(5*x);
up = 2*x .* sin(5*x) + 5*x.^2 .* cos(5*x);

% O(h^2) galīgo diferences formula: Λh+0 = (-3*u(x) + 4*u(x+h) - u(x+2h))/(2h)
% funkcijas sparse sintakse: sparse(rindu indeksi, kolonnu indeksi, vērtības, kopā rindu skaits, kopā kolonnu skaits)

D = sparse(1:N-1, 1:N-1, -3, N-1, N+1) + ...      % vienības matricu E pareizina ar (-3)
    sparse(1:N-1, 2:N,    4,  N-1, N+1) + ...     % uzliek +4 virs galvenās diagonales
    sparse(1:N-1, 3:N+1, -1,  N-1, N+1);          % uzliek –1 virs diagonāles ar +4
D = D/(2*h);
du = D*u;   % matricas D izmērs:(N-1)x(N+1)

figure(1)
set(gcf,'Position',[100 100 1000 700]);
hold on;
plot(x, up, '-o', 'color', 'k', 'markersize', 5, 'linewidth', 2);
plot(x(1:N-1), du, '--s', 'color', 'r', 'markersize', 5, 'linewidth', 2.2);
axis on;
axis([a b -4 1]);
grid on;
box on;
xlabel('$x$');
ylabel('$u''(x)$');
legend('Anal\={\i}tiskais atvasin\={a}jums','Skaitliskais atvasin\={a}jums');
set(legend,'location','southwest');
set(gcf,'PaperPosition',[0 0 12 8]);
exportgraphics(gcf,'C1_Att.png','Resolution',300);