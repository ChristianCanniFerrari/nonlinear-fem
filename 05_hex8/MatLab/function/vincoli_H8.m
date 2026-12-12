function[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod)
% bc = [nodo, fx, fy, fz, ux, uy, uz]:  f = 1 gdl vincolato, u = spostamento imposto

nv = size(bc, 1);

gdl_bc = zeros(1, 3 * nv);

for i = 1:nv
    node_bc = bc(i, 1);
    gdl_bc(3 * i - 2 : 3 * i) = 3 * node_bc - 2 : 3 * node_bc;
end

gdl_v = gdl_bc(find(bc(:, 2:4)' == 1));
gdl_a = setdiff(1:(3 * nnod), gdl_v);

uced = zeros(3 * nnod, 1);

for i = 1:nv
    node_ced = bc(i, 1);
    gdl_node_ced = 3 * node_ced - 2 : 3 * node_ced;
    uced(gdl_node_ced) = uced(gdl_node_ced) + bc(i, 5:7)';
end

u_v = uced(gdl_v);
