function [k_gl, t_gl] = assemblaggio_NL(k_gl, t_gl, k_el, t_el, node_el, ndim)
% Somma il contributo dell'elemento (rigidezza k_el e forze interne t_el)
% nei gradi di liberta' dei suoi due nodi.
n1 = node_el(1);
n2 = node_el(2);
gdl_el = [ndim*n1-(ndim-1) : ndim*n1, ndim*n2-(ndim-1) : ndim*n2];
k_gl(gdl_el, gdl_el) = k_gl(gdl_el, gdl_el) + k_el;
t_gl(gdl_el) = t_gl(gdl_el) + t_el;
end
