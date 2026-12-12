function[t_gl, k_gl, fv_gl, p_el] = forze_tangente_H8_MD(x_gl, nodes, elements, materials, kc, bvol, gp, gw, md)
% come forze_tangente_H8, con k_el_H8_MD (md = 0 standard, md = 1 mean dilatation);
% restituisce anche la pressione media di ogni elemento

nel = size(elements, 1);
nnod = size(nodes, 1);
nkc = size(kc, 1);

I = zeros(576, nel);
J = zeros(576, nel);
V = zeros(576, nel);
t_gl = zeros(3 * nnod, 1);
fv_gl = zeros(3 * nnod, 1);
p_el = zeros(nel, 1);

X_gl = reshape(nodes(:, 2:4)', [], 1);
x = reshape(x_gl, 3, [])';

for i = 1:nel
    node_el = elements(i, 3:10);
    gdl_el = reshape([3*node_el - 2; 3*node_el - 1; 3*node_el], 1, []);
    coord_el = nodes(node_el, 2:4);
    coord_el_def = x(node_el, :);
    info_el = materials(elements(i, 2), 2:3);

    [k_el, t_el, f_el, p_el(i)] = k_el_H8_MD(info_el, bvol(i, 1), bvol(i, 2), bvol(i, 3), gp, gw, coord_el, coord_el_def, md);

    I(:, i) = repmat(gdl_el', 24, 1);
    J(:, i) = reshape(repmat(gdl_el, 24, 1), [], 1);
    V(:, i) = k_el(:);
    t_gl(gdl_el) = t_gl(gdl_el) + t_el;
    fv_gl(gdl_el) = fv_gl(gdl_el) + f_el;
end

k_gl = sparse(I(:), J(:), V(:), 3 * nnod, 3 * nnod);

for i = 1:nkc                                      % molle: t = kc*u, k = kc
    node_kc = kc(i, 1);
    gdl_node_kc = 3 * node_kc - 2 : 3 * node_kc;
    t_gl(gdl_node_kc) = t_gl(gdl_node_kc) + kc(i, 2:4)' .* (x_gl(gdl_node_kc) - X_gl(gdl_node_kc));
    k_gl(gdl_node_kc, gdl_node_kc) = k_gl(gdl_node_kc, gdl_node_kc) + diag(kc(i, 2:4));
end
