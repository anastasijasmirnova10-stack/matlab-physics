% Task (c) — D'Alembert solution for vibrating string with triangular initial shape
clear; clf;

% Parameters
l = 1;          % string length
a = 1;          % wave speed
A = 1;          % max amplitude
p = 0.3 * l;    % peak position (0<p<l)

% Spatial grid
N = 1000;
x = linspace(0, l, N);

% Define the initial displacement f(x)
f = @(x) (x<=p).*A.*x/p + (x>p).*A.*(l-x)/(l-p);

% --- D'Alembert method (fixed ends, reflection principle) ---
% Function to compute u(x,t)
u = @(x,t) f_reflected(x - a*t, f, l) + f_reflected(x + a*t, f, l);

% Helper: reflected extension of f(x)
function_val = zeros(size(x));
for i = 1:length(x)
    function_val(i) = u(x(i), 0);
end

% --- Plot at t = l/(4a) and t = 3l/(4a) ---
t1 = l / (4*a);
t2 = 3*l / (4*a);

u0 = f(x);
u1 = arrayfun(@(xx) u(xx, t1), x);
u2 = arrayfun(@(xx) u(xx, t2), x);

% Plot results
plot(x, u0, 'k-', 'LineWidth', 2); hold on;
plot(x, u1, 'b--', 'LineWidth', 1.5);
plot(x, u2, 'r:', 'LineWidth', 1.5);
xline(p, '--', 'Color', [0.3 0.3 0.3]);
xlabel('x');
ylabel('u(x,t)');
legend('u(x,0)', 't = l/(4a)', 't = 3l/(4a)', 'Location', 'best');
title('D''Alembert solution for vibrating string (fixed ends)');
grid on;

% --- Helper function (nested) ---
function val = f_reflected(x, f, l)
    % periodic reflection for fixed ends
    L = 2*l;                      % reflection period
    x_mod = mod(x, L);
    if x_mod <= l
        val = f(x_mod);
    else
        val = -f(L - x_mod);
    end
end
