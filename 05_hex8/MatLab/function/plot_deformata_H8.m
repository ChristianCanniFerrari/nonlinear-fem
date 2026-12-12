function plot_deformata_H8(nodes, elements, u, amp)
% deformata (facce esterne colorate con |u|) e configurazione iniziale in grigio

facce = [1 2 3 4
         5 6 7 8
         1 2 6 5
         2 3 7 6
         3 4 8 7
         4 1 5 8];                         % le 6 facce del Hex8

conn = elements(:, 3:10);
nel = size(conn, 1);
F = zeros(6 * nel, 4);
for f = 1:6
    F(f:6:end, :) = conn(:, facce(f, :));
end

% una faccia interna appartiene a due elementi: si tengono solo quelle che compaiono una volta
[~, ~, ic] = unique(sort(F, 2), 'rows');
cnt = accumarray(ic, 1);
F = F(cnt(ic) == 1, :);

X = nodes(:, 2:4);
U = reshape(u, 3, [])';
x = X + amp * U;
u_mag = sqrt(sum(U.^2, 2));

patch('Faces', F, 'Vertices', X, 'FaceColor', 'none', 'EdgeColor', [0.7 0.7 0.7]);  hold on;
patch('Faces', F, 'Vertices', x, 'FaceVertexCData', u_mag, 'FaceColor', 'interp', 'EdgeColor', 'k');
axis equal;  view(3);  grid on;
colormap(jet);  c = colorbar;  c.Label.String = '|u|';
xlabel('X');  ylabel('Y');  zlabel('Z');
