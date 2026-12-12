function[fp_gl, kp_gl] = pressione_H8(x_gl, press, nnod, gp, gw, lam, tipo)
% forze nodali e matrice tangente (sparsa) della pressione follower su tutte le facce caricate
%   press = [ID, n1, n2, n3, n4, p]: nodi della faccia in senso antiorario visti dall'esterno, p nominale
%   lam   : moltiplicatore di carico (pressione applicata = lam * p)

nf = size(press, 1);                                   % numero di facce caricate

I = zeros(144, nf);                                    % indici di riga per la matrice sparsa (12 x 12 per faccia)
J = zeros(144, nf);                                    % indici di colonna
V = zeros(144, nf);                                    % valori
fp_gl = zeros(3 * nnod, 1);                            % forze di pressione globali

x = reshape(x_gl, 3, [])';                             % posizioni attuali, una riga per nodo

for i = 1:nf
    node_f = press(i, 2:5);                                               % nodi della faccia
    gdl_f = reshape([3*node_f - 2; 3*node_f - 1; 3*node_f], 1, []);       % gradi di liberta' della faccia

    [k_f, f_f] = k_el_pressione(lam * press(i, 6), gp, gw, x(node_f, :), tipo);   % faccia sulla geometria attuale

    I(:, i) = repmat(gdl_f', 12, 1);                                      % righe di k_f
    J(:, i) = reshape(repmat(gdl_f, 12, 1), [], 1);                       % colonne di k_f
    V(:, i) = k_f(:);                                                     % valori di k_f
    fp_gl(gdl_f) = fp_gl(gdl_f) + f_f;                                    % assembla le forze
end

kp_gl = sparse(I(:), J(:), V(:), 3 * nnod, 3 * nnod);                     % matrice di pressione globale
