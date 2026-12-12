function plot_campo_H8(nodes, elements, u, amp, val_el, etichetta)
% deformata con le facce esterne colorate con un valore per elemento (J, von Mises, p, ...)

facce = [1 2 3 4
         5 6 7 8
         1 2 6 5
         2 3 7 6
         3 4 8 7
         4 1 5 8];

conn = elements(:, 3:10);
nel = size(conn, 1);
F = zeros(6 * nel, 4);
for f = 1:6
    F(f:6:end, :) = conn(:, facce(f, :));
end
el = repelem((1:nel)', 6);                 % elemento a cui appartiene ogni faccia

[~, ~, ic] = unique(sort(F, 2), 'rows');
cnt = accumarray(ic, 1);
esterne = cnt(ic) == 1;                    % facce esterne: compaiono una sola volta
F = F(esterne, :);
el = el(esterne);

x = nodes(:, 2:4) + amp * reshape(u, 3, [])';

patch('Faces', F, 'Vertices', x, 'FaceVertexCData', val_el(el), 'FaceColor', 'flat', 'EdgeColor', 'k');
axis equal;  view(3);  grid on;
colormap(turbo);  c = colorbar;  c.Label.String = etichetta;
xlabel('X');  ylabel('Y');  zlabel('Z');
