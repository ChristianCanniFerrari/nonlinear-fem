function plot_deformata_Q4(nodes, elements, u, amp)

ux = u(1:2:end);
uy = u(2:2:end);

u_mag = sqrt(ux.^2 + uy.^2);

coord_ind = nodes(:, 2:3);

coord_def = [nodes(:, 2) + ux * amp,  nodes(:, 3) + uy * amp];

connet = elements(:, 3:6);

hold on; grid on; axis equal;

colormap('turbo');
colorbar;

patch('Faces', connet, 'Vertices', coord_def, ...
      'FaceVertexCData', u_mag, ...
      'FaceColor', 'interp', ...
      'EdgeColor', 'k', ...
      'LineStyle', '-', ...
      'LineWidth', 1);
patch('Faces', connet, 'Vertices', coord_ind, 'FaceColor', 'None', ...
      'EdgeColor', [0.5 0.5 0.5], ...
      'LineStyle', '--', ...
      'LineWidth', 1);
