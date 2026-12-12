function[f_gl] = carichi_H8(loads, nnod)
% loads = [nodo, Fx, Fy, Fz]

nload = size(loads, 1);      % numero di nodi caricati

f_gl = zeros(3 * nnod, 1);

for i = 1:nload
    node_loaded = loads(i, 1);
    gdl_node_loaded = 3 * node_loaded - 2 : 3 * node_loaded;
    f_gl(gdl_node_loaded) = f_gl(gdl_node_loaded) + loads(i, 2:4)';
end
