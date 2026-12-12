out_dir = 'Es_Patch_NL';
if ~exist(out_dir, 'dir')
    mkdir(out_dir); 
end

E = 250;
nu = 0.25;          

nodes = [1     0      0
         2     0.45   0
         3     1      0
         4     0      0.55
         5     0.4    0.6
         6     1      0.45
         7     0      1
         8     0.6    1
         9     1      1];
writematrix(nodes, fullfile(out_dir, 'nodes_Patch_NL.txt'), 'Delimiter', ' ');

elements = [1    1    1    2    5    4
            2    1    2    3    6    5
            3    1    4    5    8    7
            4    1    5    6    9    8];
writematrix(elements, fullfile(out_dir, 'elements_Patch_NL.txt'), 'Delimiter', ' ');

bordo = [1 2 3 4 6 7 8 9]';                     % tutti i nodi tranne il 5
X = nodes(bordo, 2:3);
bc = [bordo, ones(8, 1), ones(8, 1), X(:, 1), -0.25 * X(:, 2)];    % u = (X, -Y/4)
writematrix(bc, fullfile(out_dir, 'bc_Patch_NL.txt'), 'Delimiter', ' ');

loads = [5   0   0];                            % nessun carico
writematrix(loads, fullfile(out_dir, 'loads_Patch_NL.txt'), 'Delimiter', ' ');

kc = [5   0   0];                               % nessuna molla
writematrix(kc, fullfile(out_dir, 'kc_Patch_NL.txt'), 'Delimiter', ' ');

materials = [1  E  nu];
writematrix(materials, fullfile(out_dir, 'materials_Patch_NL.txt'), 'Delimiter', ' ');
