
% Lineāra diferenciālvienādojumu sistēma: 
% du/dt = -11*u + 100*v
% dv/dt = u - 11*v

A = [-11 100; 1 -11];   % matrica no dv sistēmas koeficientiem
tau = 0.1;              % dotais soļa garums

% pārejas matrica R(τ) priekš dotās RK metodes:
% R = I + τ*A + (τ^2)/2 * A^2
R = eye(2) + tau*A + 0.5*(tau^2)*(A*A);

% atrast R īpašvērtības ar funkciju eig:
eig_vert = eig(R);

fprintf('Pārejas matrica R(τ) :\n');
disp(R);

fprintf('R(τ) īpašvertības :\n');
disp(eig_vert);

fprintf('Īpašvertības pēc absolūtās vērtības :\n');
disp(abs(eig_vert));

% stabilitātes pārbaude :
% metode ir absolūti stabila, ja VISU īpašvertību moduļi ir ≤ 1
if all(abs(eig_vert) <= 1)
    fprintf('\nMETODE IR ABSOLŪTI STABILA ar soli τ = %.1f, jo visi |λ| ≤ 1\n', tau);
else
    fprintf('\nMETODE NAV ABSOLŪTI STABILA ar soli τ = %.1f, jo vismaz 1 |λ| > 1\n', tau);
end
