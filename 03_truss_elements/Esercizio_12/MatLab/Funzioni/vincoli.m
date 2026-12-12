function [gdl_a, gdl_v, u_v] = vincoli(bc, ndim, nnod)
% Gradi di liberta' vincolati (gdl_v) e liberi (gdl_a), spostamenti imposti u_v
% (ndim gdl per nodo).
nv = size(bc, 1);
gdl_bc = zeros(1, ndim*nv);
u_ced = zeros(ndim*nnod, 1);
for i = 1:nv
    gdl_node_bc = ndim*bc(i, 1)-(ndim-1) : ndim*bc(i, 1);
    gdl_bc(ndim*i-(ndim-1) : ndim*i) = gdl_node_bc;
    u_ced(gdl_node_bc) = bc(i, ndim+2 : 2*ndim+1)';
end
gdl_v = gdl_bc(find(bc(:, 2:ndim+1)' == 1));     %#ok<FNDSB>
gdl_a = setdiff(1:ndim*nnod, gdl_v);
u_v = u_ced(gdl_v);
end
