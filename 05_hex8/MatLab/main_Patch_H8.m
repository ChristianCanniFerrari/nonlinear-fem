clear; clc; close all;
addpath('function');

%% 1. Lettura dei dati
nome = 'Patch_H8';
cartella = ['Es_', nome];

elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);
nnod = size(nodes, 1);
bvol = zeros(nel, 3);

%% 2. Carichi, vincoli, punti di Gauss, controllo della mesh
f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);

[vol, detJ_min] = controlla_mesh_H8(nodes, elements, gp, gw);
fprintf('mesh: %d elementi, %d nodi, volume %.6f, det J minimo %.3e\n', nel, nnod, sum(vol), min(detJ_min));

%% 3. Soluzione
[u, R, k_gl] = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw);

%% 4. Spostamenti dei nodi interni contro il campo esatto
X = nodes(:, 2:4);
u_es = 1e-3 * [(2*X(:, 1) + X(:, 2) + X(:, 3))/2, (X(:, 1) + 2*X(:, 2) + X(:, 3))/2, (X(:, 1) + X(:, 2) + 2*X(:, 3))/2];
u_es = reshape(u_es', [], 1);
fprintf('max |u - u_esatto| nei nodi liberi: %.2e   (u ~ 1e-3)\n', max(abs(u(gdl_a) - u_es(gdl_a))));

%% 5. Tensioni in tutti i punti di Gauss
sig = [];
for i = 1:nel
    node_el = elements(i, 3:10);
    gdl_el = reshape([3*node_el - 2; 3*node_el - 1; 3*node_el], 1, []);
    sig = [sig; tensioni_H8(materials(elements(i, 2), 2:3), gp, nodes(node_el, 2:4), u(gdl_el))];  %#ok<AGROW>
end
fprintf('tensioni in %d punti di Gauss:\n', size(sig, 1));
nomi = {'s11', 's22', 's33', 's12', 's13', 's23'};
esatte = [2000 2000 2000 400 400 400];
for c = 1:6
    fprintf('   %s  min %.6f  max %.6f   (esatto %g)\n', nomi{c}, min(sig(:, c)), max(sig(:, c)), esatte(c));
end

figure('Color', 'w');
plot_deformata_H8(nodes, elements, u, 100);
title('Patch test 3D, deformata (amp = 100)');
