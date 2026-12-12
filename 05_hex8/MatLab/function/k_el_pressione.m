function[k_p, f_p] = k_el_pressione(p, gp, gw, x_f, tipo)
% faccia Quad4 caricata da una pressione follower p (positiva = compressione, t = -p n)
%   x_f  (4 x 3): coordinate ATTUALI dei 4 nodi, in senso antiorario visti dall'esterno (normale uscente)
%   tipo        : 'simm' = matrice simmetrica del libro (9.48-9.49), 'esatta' = linearizzazione esatta (8.22)
%   f_p  (12 x 1): forze nodali equivalenti  F_a = -p int N_a (x_xi x x_eta) dxi deta   (Bonet 8.21, t = -p n)
%   k_p  (12 x 12): contributo alla tangente, da SOMMARE a K:  K = K_c + K_sigma + K_p   (Bonet 9.50, p -> -p)

f_p = zeros(12, 1);                                    % forze nodali della faccia
k_p = zeros(12, 12);                                   % matrice di pressione della faccia

for i = 1:numel(gp)
    for j = 1:numel(gp)
        [N, dN] = forma_Q4(gp(i), gp(j));              % funzioni di forma e derivate nel punto di Gauss
        w = gw(i) * gw(j);                             % peso del punto di Gauss
        x_xi = (dN(1, :) * x_f)';                      % vettore tangente dx/dxi  = sum_a dN_a/dxi  x_a
        x_eta = (dN(2, :) * x_f)';                     % vettore tangente dx/deta = sum_a dN_a/deta x_a
        n_da = cross(x_xi, x_eta);                     % n da / (dxi deta) = x_xi x x_eta (Bonet 8.20)

        for a = 1:4
            ia = 3*a - 2 : 3*a;                        % gdl locali del nodo a
            f_p(ia) = f_p(ia) - p * N(a) * n_da * w;   % F_a = -p N_a (x_xi x x_eta) w

            for b = 1:4
                ib = 3*b - 2 : 3*b;                    % gdl locali del nodo b
                if strcmp(tipo, 'simm')
                    k = 0.5 * p * (x_xi  * (dN(2, a) * N(b) - dN(2, b) * N(a)) ...    % vettore k_p,ab (9.48)
                                 - x_eta * (dN(1, a) * N(b) - dN(1, b) * N(a))) * w;
                    k_p(ia, ib) = k_p(ia, ib) - mat_skew(k);                         % K_p,ab = E k_p,ab = -[k]x (9.49)
                else
                    k_p(ia, ib) = k_p(ia, ib) + p * N(a) * (dN(2, b) * mat_skew(x_xi) ...   % esatta (dalla Bonet 8.22)
                                                          - dN(1, b) * mat_skew(x_eta)) * w;
                end
            end
        end
    end
end
