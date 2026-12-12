function[N, dN_dxi] = forma_H8(xi, eta, zeta)

% segni delle coordinate di riferimento dei nodi: nodi 1-4 sulla faccia zeta = -1, 5-8 su zeta = +1
xa = [-1   1   1  -1  -1   1   1  -1];
ea = [-1  -1   1   1  -1  -1   1   1];
za = [-1  -1  -1  -1   1   1   1   1];

N = 1/8 * (1 + xa*xi) .* (1 + ea*eta) .* (1 + za*zeta);          % 1 x 8

dN_dxi = 1/8 * [xa .* (1 + ea*eta) .* (1 + za*zeta)               % dN/dxi    3 x 8
                ea .* (1 + xa*xi)  .* (1 + za*zeta)               % dN/deta
                za .* (1 + xa*xi)  .* (1 + ea*eta)];              % dN/dzeta
