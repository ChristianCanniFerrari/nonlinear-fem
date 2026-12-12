function plot_J_Q4(nodes, elements, u)

nel = size(elements, 1);                                    % Numero di elementi
coord_def = nodes(:, 2:3) + [u(1:2:end), u(2:2:end)];       % Posizioni attuali
J_el = zeros(nel, 1);                                       % J di ogni elemento

dN_dxi = 0.25 * [-1  1  1  -1
                 -1 -1  1   1];                             % derivate funzioni di forma nel centro

for i = 1:nel
    node_el = elements(i, 3:6);
    dN_dX = (dN_dxi * nodes(node_el, 2:3))\dN_dxi;
    F = coord_def(node_el, :)' * dN_dX';
    J_el(i) = det(F);
end

figure('Name', 'J = det F', 'Color', 'w');
hold on; grid on; axis equal;
patch('Faces', elements(:, 3:6), 'Vertices', coord_def, ...
      'FaceVertexCData', J_el, 'FaceColor', 'flat', 'EdgeColor', 'k');
colormap('turbo');
colorbar;

[Jmin, emin] = min(J_el);
title(sprintf('J = det F  (min %.3f  nell''elemento %d, max %.3f)', Jmin, emin, max(J_el)));