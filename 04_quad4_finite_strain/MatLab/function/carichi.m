function[f_gl] = carichi(loads, nnod)

nload = size(loads, 1);      % numero di nodi caricati

f_gl = zeros(2 * nnod, 1);   % inizializzo forza glabale

for i = 1:nload
    node_loaded = loads(i, 1);
    gdl_node_loaded = 2 * node_loaded - 1 : 2 * node_loaded;
    f_gl(gdl_node_loaded) = f_gl(gdl_node_loaded) + loads(i, 2:3)';
end