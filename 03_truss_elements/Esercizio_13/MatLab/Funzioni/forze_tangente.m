function [t_gl, k_gl] = forze_tangente(x_gl, X_gl, elements, ndim)
% Forze interne e matrice tangente globali nella configurazione attuale x_gl:
% ciclo sugli elementi, ripetuto a ogni iterazione di Newton.
ngdl = numel(x_gl);
k_gl = zeros(ngdl);
t_gl = zeros(ngdl, 1);
x = reshape(x_gl, ndim, [])';                   % coordinate attuali (righe = nodi)
X = reshape(X_gl, ndim, [])';                   % coordinate iniziali
for i = 1:size(elements, 1)
    node_el = elements(i, 2:3);
    info_el = elements(i, 4:end);
    [t_el, k_el] = asta_NL(x(node_el, :), X(node_el, :), info_el);
    [k_gl, t_gl] = assemblaggio_NL(k_gl, t_gl, k_el, t_el, node_el, ndim);
end
end
