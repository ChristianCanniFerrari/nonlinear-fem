function plot_deformata(nodes, elements, u, amp)
% Deformata (2D) colorata con il modulo dello spostamento.
% Gli spostamenti sono grandi e reali: di solito amp = 1.
ux = u(1:2:end); uy = u(2:2:end);
u_mag = sqrt(ux.^2 + uy.^2);
udef = nodes(:, 2) + ux*amp;
vdef = nodes(:, 3) + uy*amp;
hold on; grid on; axis equal;
colormap('turbo'); colorbar;
for i = 1:size(elements, 1)
    n1 = elements(i, 2); n2 = elements(i, 3);
    plot(nodes([n1 n2], 2), nodes([n1 n2], 3), 'Color', [0.7 0.7 0.7], 'LineStyle', '--');
    patch([udef(n1) udef(n2)], [vdef(n1) vdef(n2)], [u_mag(n1) u_mag(n2)], ...
          'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 1.2);
end
clim([min(u_mag), max(u_mag)]);
end
