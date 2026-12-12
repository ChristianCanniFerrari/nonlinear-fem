function[k_gl, t_gl, f_gl] = assemblaggio_Q4_NL(k_gl, t_gl, f_gl, k_el, t_el, f_el, nodes_el)

nnod = length(nodes_el);

gdl_el = zeros(1, 2 * nnod);

for i = 1:nnod
    gdl_el(2 * i - 1) = 2 * nodes_el(i) - 1;
    gdl_el(2 * i) = 2 * nodes_el(i);
end

k_gl(gdl_el, gdl_el) = k_gl(gdl_el, gdl_el) + k_el;
t_gl(gdl_el) = t_gl(gdl_el) + t_el;
f_gl(gdl_el) = f_gl(gdl_el) + f_el;