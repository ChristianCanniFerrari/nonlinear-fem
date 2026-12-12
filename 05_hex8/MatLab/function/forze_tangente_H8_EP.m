function[t_gl, k_gl, fv_gl, invCp_gl_n, ep_gl_n] = forze_tangente_H8_EP(x_gl, nodes, elements, materials, kc, bvol, ...
                                                                       gp, gw, invCp_gl, ep_gl)
% come forze_tangente_H8_MD, con k_el_H8_EP: in piu' riceve lo stato plastico del passo n
% e restituisce quello aggiornato
%   invCp_gl (3 x 3 x 8 x nel): C_p^-1 nei punti di Gauss di ogni elemento
%   ep_gl    (8 x nel)        : deformazione plastica equivalente

nel = size(elements, 1);                           % numero di elementi
nnod = size(nodes, 1);                             % numero di nodi
nkc = size(kc, 1);                                 % numero di molle

I = zeros(576, nel);                               % indici di riga per la matrice sparsa
J = zeros(576, nel);                               % indici di colonna
V = zeros(576, nel);                               % valori
t_gl = zeros(3 * nnod, 1);                         % forze interne globali
fv_gl = zeros(3 * nnod, 1);                        % forze di volume globali
invCp_gl_n = zeros(3, 3, 8, nel);                  % stato aggiornato: C_p^-1
ep_gl_n = zeros(8, nel);                           % stato aggiornato: deformazione plastica equivalente

X_gl = reshape(nodes(:, 2:4)', [], 1);             % posizioni iniziali
x = reshape(x_gl, 3, [])';                         % posizioni attuali, una riga per nodo

for i = 1:nel
    node_el = elements(i, 3:10);                                      % nodi dell'elemento
    gdl_el = reshape([3*node_el - 2; 3*node_el - 1; 3*node_el], 1, []);   % gradi di liberta' dell'elemento
    coord_el = nodes(node_el, 2:4);                                   % coordinate iniziali
    coord_el_def = x(node_el, :);                                     % coordinate attuali
    info_el = materials(elements(i, 2), 2:5);                         % [E, nu, ty0, H]

    [k_el, t_el, f_el, invCp_gl_n(:, :, :, i), ep_gl_n(:, i)] = ...                  % elemento con il suo stato
        k_el_H8_EP(info_el, bvol(i, 1), bvol(i, 2), bvol(i, 3), gp, gw, coord_el, coord_el_def, ...
                   invCp_gl(:, :, :, i), ep_gl(:, i));

    I(:, i) = repmat(gdl_el', 24, 1);                                 % righe di k_el
    J(:, i) = reshape(repmat(gdl_el, 24, 1), [], 1);                  % colonne di k_el
    V(:, i) = k_el(:);                                                % valori di k_el
    t_gl(gdl_el) = t_gl(gdl_el) + t_el;                               % assembla le forze interne
    fv_gl(gdl_el) = fv_gl(gdl_el) + f_el;                             % assembla le forze di volume
end

k_gl = sparse(I(:), J(:), V(:), 3 * nnod, 3 * nnod);                  % matrice tangente globale

for i = 1:nkc                                      % molle: t = kc*u, k = kc
    node_kc = kc(i, 1);                                               % nodo della molla
    gdl_node_kc = 3 * node_kc - 2 : 3 * node_kc;                      % suoi gradi di liberta'
    t_gl(gdl_node_kc) = t_gl(gdl_node_kc) + kc(i, 2:4)' .* (x_gl(gdl_node_kc) - X_gl(gdl_node_kc));   % forza della molla
    k_gl(gdl_node_kc, gdl_node_kc) = k_gl(gdl_node_kc, gdl_node_kc) + diag(kc(i, 2:4));             % rigidezza della molla
end
