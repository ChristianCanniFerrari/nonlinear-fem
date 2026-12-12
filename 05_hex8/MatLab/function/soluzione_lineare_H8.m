function[u, R, k_gl] = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw)
% assemblaggio con matrice sparsa e soluzione del problema lineare
% u = spostamenti, R = K u - f (reazioni sui gdl vincolati), k_gl = matrice di rigidezza

nel = size(elements, 1);
nnod = size(nodes, 1);

% ogni elemento da' 24 x 24 = 576 termini: si salvano riga, colonna e valore
I = zeros(576, nel);
J = zeros(576, nel);
V = zeros(576, nel);
f_tot = f_gl;

for i = 1:nel
    node_el = elements(i, 3:10);
    gdl_el = reshape([3*node_el - 2; 3*node_el - 1; 3*node_el], 1, []);     % 24 gdl dell'elemento
    info_el = materials(elements(i, 2), 2:3);
    coord_el = nodes(node_el, 2:4);

    [k_el, f_el] = k_el_H8(info_el, bvol(i, 1), bvol(i, 2), bvol(i, 3), gp, gw, coord_el);

    I(:, i) = repmat(gdl_el', 24, 1);                  % riga di k_el(:)
    J(:, i) = reshape(repmat(gdl_el, 24, 1), [], 1);   % colonna di k_el(:)
    V(:, i) = k_el(:);
    f_tot(gdl_el) = f_tot(gdl_el) + f_el;
end

k_gl = sparse(I(:), J(:), V(:), 3 * nnod, 3 * nnod);  % i termini con gli stessi indici si sommano

% molle concentrate
for i = 1:size(kc, 1)
    g = 3 * kc(i, 1) - 2 : 3 * kc(i, 1);
    k_gl(g, g) = k_gl(g, g) + diag(kc(i, 2:4));
end

u = zeros(3 * nnod, 1);
u(gdl_v) = u_v;
u(gdl_a) = k_gl(gdl_a, gdl_a)\(f_tot(gdl_a) - k_gl(gdl_a, gdl_v) * u_v);

R = k_gl * u - f_tot;
