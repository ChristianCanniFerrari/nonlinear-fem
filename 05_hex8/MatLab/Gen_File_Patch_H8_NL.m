% Patch test di Bonet in 3D: stessa mesh distorta del Patch_H8, sul contorno x = (2X, 3Y/4, 3Z/4)
addpath('function');

out_dir = 'Es_Patch_H8_NL';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

E = 250;
nu = 0.25;                                 % mu = lambda = 100

[nodes, elements] = mesh_H8(1, 1, 1, 3, 3, 3);
X = nodes(:, 2:4);
interni = find(all(X > 1e-9 & X < 1 - 1e-9, 2));
n = nodes(interni, 1);
nodes(interni, 2:4) = nodes(interni, 2:4) + 0.08 * [cos(3*n), sin(5*n), cos(7*n)];
writematrix(nodes, fullfile(out_dir, 'nodes_Patch_H8_NL.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Patch_H8_NL.txt'), 'Delimiter', ' ');

bordo = setdiff((1:size(nodes, 1))', interni);
Xb = nodes(bordo, 2:4);
bc = [nodes(bordo, 1), ones(numel(bordo), 3), Xb(:, 1), -0.25 * Xb(:, 2), -0.25 * Xb(:, 3)];   % u = (X, -Y/4, -Z/4)
writematrix(bc, fullfile(out_dir, 'bc_Patch_H8_NL.txt'), 'Delimiter', ' ');

loads = [1  0  0  0];
writematrix(loads, fullfile(out_dir, 'loads_Patch_H8_NL.txt'), 'Delimiter', ' ');

kc = [1  0  0  0];
writematrix(kc, fullfile(out_dir, 'kc_Patch_H8_NL.txt'), 'Delimiter', ' ');

materials = [1  E  nu];
writematrix(materials, fullfile(out_dir, 'materials_Patch_H8_NL.txt'), 'Delimiter', ' ');
