function f_gl = carichi(loads, ndim, nnod)
% Vettore dei carichi nodali di riferimento (il carico applicato e' lam*f_gl)
f_gl = zeros(ndim*nnod, 1);
for i = 1:size(loads, 1)
    gdl_node_load = ndim*loads(i, 1)-(ndim-1) : ndim*loads(i, 1);
    f_gl(gdl_node_load) = f_gl(gdl_node_load) + loads(i, 2:end)';
end
end
