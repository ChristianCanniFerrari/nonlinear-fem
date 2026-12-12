function[gdl_a, gdl_v, u_v] = vincoli(bc, nnod)

nv = size(bc, 1);

gdl_bc = zeros(1, 2 * nv);

for i = 1:nv
    node_bc = bc(i, 1);
    gdl_node_bc = 2 * node_bc - 1 : 2 * node_bc;
    gdl_bc(2 * i - 1 : 2 * i) = gdl_node_bc;
end

gdl_v = gdl_bc(find(bc(:, 2:3)' == 1));  
gdl_a = setdiff(1:(2 * nnod), gdl_v);

uced = zeros(2 * nnod, 1);

for i = 1:nv
    node_ced = bc(i, 1);
    gdl_node_ced = 2 * node_ced - 1 : 2 * node_ced;
    uced(gdl_node_ced) = uced(gdl_node_ced) + bc(i, 4:5)';
end

u_v = uced(gdl_v);