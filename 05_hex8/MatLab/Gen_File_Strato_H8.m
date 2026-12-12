% Strato di Hex8 (spessore t = 1) estruso dal tuo esercizio Mio_20 (Quad4), con u_z = 0 ovunque:
% deve dare la stessa soluzione del Quad4 in deformazione piana
addpath('function');

nome2 = 'Mio_20_NL';
cartella2 = ['Es_', nome2];
elements2 = load(fullfile(cartella2, ['elements_', nome2, '.txt']));
nodes2 = load(fullfile(cartella2, ['nodes_', nome2, '.txt']));
bc2 = load(fullfile(cartella2, ['bc_', nome2, '.txt']));
loads2 = load(fullfile(cartella2, ['loads_', nome2, '.txt']));
materials = load(fullfile(cartella2, ['materials_', nome2, '.txt']));
kc2 = load(fullfile(cartella2, ['kc_', nome2, '.txt']));
nnod2 = size(nodes2, 1);

out_dir = 'Es_Strato_Mio_20_H8';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

t = 1;
[nodes, elements] = estrudi_Q4(nodes2, elements2, t);
nnod = size(nodes, 1);
writematrix(nodes, fullfile(out_dir, 'nodes_Strato_Mio_20_H8.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Strato_Mio_20_H8.txt'), 'Delimiter', ' ');

% vincoli: u_z = 0 in tutti i nodi; i vincoli del 2D su entrambe le copie del nodo
bc = [(1:nnod)', zeros(nnod, 2), ones(nnod, 1), zeros(nnod, 3)];
for r = 1:size(bc2, 1)
    for m = [bc2(r, 1), bc2(r, 1) + nnod2]
        bc(m, 2:3) = bc2(r, 2:3);          % fx, fy
        bc(m, 5:6) = bc2(r, 4:5);          % ux, uy imposti (cedimento del nodo 1)
    end
end
writematrix(bc, fullfile(out_dir, 'bc_Strato_Mio_20_H8.txt'), 'Delimiter', ' ');

% carichi e molle: meta' su ciascuna copia del nodo
nl = size(loads2, 1);
loads = [loads2(:, 1),          loads2(:, 2:3)/2, zeros(nl, 1)
         loads2(:, 1) + nnod2,  loads2(:, 2:3)/2, zeros(nl, 1)];
writematrix(loads, fullfile(out_dir, 'loads_Strato_Mio_20_H8.txt'), 'Delimiter', ' ');

nk = size(kc2, 1);
kc = [kc2(:, 1),          kc2(:, 2:3)/2, zeros(nk, 1)
      kc2(:, 1) + nnod2,  kc2(:, 2:3)/2, zeros(nk, 1)];
writematrix(kc, fullfile(out_dir, 'kc_Strato_Mio_20_H8.txt'), 'Delimiter', ' ');

writematrix(materials, fullfile(out_dir, 'materials_Strato_Mio_20_H8.txt'), 'Delimiter', ' ');
