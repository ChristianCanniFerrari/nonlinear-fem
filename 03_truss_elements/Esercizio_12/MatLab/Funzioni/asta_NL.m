function [t_el, k_el] = asta_NL(x_el, X_el, info_el)
% Elemento asta non lineare (Bonet cap. 3).
% x_el, X_el: coordinate attuali e iniziali dei due nodi (righe = nodi)
% t_el: forze interne, eq. (3.19);  k_el: matrice tangente, eq. (3.28)
%% 1. Estrazione delle proprieta' dell'elemento
E = info_el(1);
A = info_el(2);
%% 2. Geometria iniziale e attuale (cambia a ogni iterazione)
L = norm(X_el(2, :) - X_el(1, :)); V = A*L;
l = norm(x_el(2, :) - x_el(1, :));
n = (x_el(2, :) - x_el(1, :))'/l;               % versore attuale, eq. (3.1)
%% 3. Legge costitutiva e forze interne
tau = E*log(l/L);                               % Kirchhoff, eq. (3.16)
T = tau*V/l;                                    % sforzo normale
t_el = [-T*n; T*n];
%% 4. Matrice tangente
k = V/l^2*(E - 2*tau);                          % eq. (3.29)
k_bb = k*(n*n') + T/l*eye(numel(n));            % eq. (3.28)
k_el = [k_bb, -k_bb; -k_bb, k_bb];
end
