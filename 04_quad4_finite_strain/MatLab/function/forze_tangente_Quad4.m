function[t_gl, k_gl, fv_gl] = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw)

nel = size(elements, 1);
nnod = size(nodes, 1);
nkc = size(kc, 1);

k_gl = zeros(2 * nnod);
t_gl = zeros(2 * nnod, 1);
fv_gl = zeros(2 * nnod, 1);

X_gl = reshape(nodes(:, 2:3)', [], 1);
x = reshape(x_gl, 2, [])';

for i = 1:nel
    node_el = elements(i, 3:6);
    coord_el = nodes(node_el, 2:3);
    coord_el_def = x(node_el, :);
    info_el = materials(elements(i, 2), 2:3);

    [k_el, t_el, f_el] = k_el_Q4_NL(info_el, bvol(i, 1), bvol(i, 2), gp, gw, coord_el, coord_el_def);
    [k_gl, t_gl, fv_gl] = assemblaggio_Q4_NL(k_gl, t_gl, fv_gl, k_el, t_el, f_el, node_el);
end


for i = 1:nkc
    node_kc = kc(i, 1);
    gdl_node_kc = 2 * node_kc - 1 : 2 * node_kc;
    t_gl(gdl_node_kc) = t_gl(gdl_node_kc) + kc(i, 2:3)' .* (x_gl(gdl_node_kc) - X_gl(gdl_node_kc));
    k_gl(gdl_node_kc, gdl_node_kc) = k_gl(gdl_node_kc, gdl_node_kc) + diag(kc(i, 2:3)');
end