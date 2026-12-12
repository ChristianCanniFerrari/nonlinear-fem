% Patch test 3D: cubo unitario 3 x 3 x 3 Hex8, nodi interni spostati (elementi distorti),
% sul contorno spostamenti lineari (MacNeal-Harder):  eps_x = eps_y = eps_z = gamma = 1e-3
addpath('function');

out_dir = 'Es_Patch_H8';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

E = 1e6;
nu = 0.25;

[nodes, elements] = mesh_H8(1, 1, 1, 3, 3, 3);

X = nodes(:, 2:4);
interni = find(all(X > 1e-9 & X < 1 - 1e-9, 2));          % 8 nodi interni
n = nodes(interni, 1);
nodes(interni, 2:4) = nodes(interni, 2:4) + 0.08 * [cos(3*n), sin(5*n), cos(7*n)];
writematrix(nodes, fullfile(out_dir, 'nodes_Patch_H8.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Patch_H8.txt'), 'Delimiter', ' ');

bordo = setdiff((1:size(nodes, 1))', interni);
Xb = nodes(bordo, 2:4);
u_b = 1e-3 * [(2*Xb(:, 1) + Xb(:, 2) + Xb(:, 3))/2, ...
              (Xb(:, 1) + 2*Xb(:, 2) + Xb(:, 3))/2, ...
              (Xb(:, 1) + Xb(:, 2) + 2*Xb(:, 3))/2];
bc = [nodes(bordo, 1), ones(numel(bordo), 3), u_b];
writematrix(bc, fullfile(out_dir, 'bc_Patch_H8.txt'), 'Delimiter', ' ');

loads = [1  0  0  0];                      % nessun carico
writematrix(loads, fullfile(out_dir, 'loads_Patch_H8.txt'), 'Delimiter', ' ');

kc = [1  0  0  0];                         % nessuna molla
writematrix(kc, fullfile(out_dir, 'kc_Patch_H8.txt'), 'Delimiter', ' ');

materials = [1  E  nu];
writematrix(materials, fullfile(out_dir, 'materials_Patch_H8.txt'), 'Delimiter', ' ');
