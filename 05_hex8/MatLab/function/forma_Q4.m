function[N, dN] = forma_Q4(xi, eta)
% funzioni di forma del Quad4 (faccia di un Hex8) e loro derivate nel punto (xi, eta)
%   N  (1 x 4): N_a
%   dN (2 x 4): riga 1 = dN_a/dxi, riga 2 = dN_a/deta

xi_n = [-1  1  1 -1];                                  % coordinata xi dei 4 nodi (ordine antiorario)
eta_n = [-1 -1  1  1];                                 % coordinata eta dei 4 nodi

N = 0.25 * (1 + xi_n * xi) .* (1 + eta_n * eta);       % N_a = (1 + xi_a xi)(1 + eta_a eta)/4
dN = 0.25 * [xi_n .* (1 + eta_n * eta);                % dN_a/dxi  = xi_a (1 + eta_a eta)/4
             eta_n .* (1 + xi_n * xi)];                % dN_a/deta = eta_a (1 + xi_a xi)/4
