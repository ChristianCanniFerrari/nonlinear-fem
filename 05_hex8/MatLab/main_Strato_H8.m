clear; clc; close all;
addpath('function');

[gp, gw] = Gauss(-1, 1, 2);

%% 1. Quad4 lineare (deformazione piana): il tuo Mio_20 con le forze di volume del main
nome2 = 'Mio_20_NL';
cartella2 = ['Es_', nome2];
elements2 = load(fullfile(cartella2, ['elements_', nome2, '.txt']));
nodes2 = load(fullfile(cartella2, ['nodes_', nome2, '.txt']));
bc2 = load(fullfile(cartella2, ['bc_', nome2, '.txt']));
loads2 = load(fullfile(cartella2, ['loads_', nome2, '.txt']));
materials2 = load(fullfile(cartella2, ['materials_', nome2, '.txt']));
kc2 = load(fullfile(cartella2, ['kc_', nome2, '.txt']));

nel2 = size(elements2, 1);
nnod2 = size(nodes2, 1);
bvol2 = zeros(nel2, 2);
bvol2([5, 7], 1) = 20;
bvol2(6, 2) = -20;

f2 = carichi(loads2, nnod2);
[gdl_a2, gdl_v2, u_v2] = vincoli(bc2, nnod2);
k2 = zeros(2 * nnod2);
for i = 1:nel2
    node_el = elements2(i, 3:6);
    [k_el, f_el] = k_el_Q_4(materials2(elements2(i, 2), 2:3), bvol2(i, 1), bvol2(i, 2), gp, gw, nodes2(node_el, 2:3));
    [k2, ~, f2] = assemblaggio_Q4_NL(k2, zeros(2 * nnod2, 1), f2, k_el, zeros(8, 1), f_el, node_el);
end
for i = 1:size(kc2, 1)
    g = 2 * kc2(i, 1) - 1 : 2 * kc2(i, 1);
    k2(g, g) = k2(g, g) + diag(kc2(i, 2:3)');
end
u2 = zeros(2 * nnod2, 1);
u2(gdl_v2) = u_v2;
u2(gdl_a2) = k2(gdl_a2, gdl_a2)\(f2(gdl_a2) - k2(gdl_a2, gdl_v2) * u_v2);

%% 2. Hex8 lineare sullo strato estruso
nome = 'Strato_Mio_20_H8';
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
bvol([5, 7], 1) = 20;
bvol(6, 2) = -20;

f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
[u, R, k_gl] = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw);

%% 3. Confronto
U = reshape(u, 3, [])';
U0 = U(1:nnod2, :);                        % faccia Z = 0
U1 = U(nnod2 + 1:end, :);                  % faccia Z = t
U2 = reshape(u2, 2, [])';

fprintf('max |u_H8(Z=0) - u_Q4|         = %.2e\n', max(max(abs(U0(:, 1:2) - U2))));
fprintf('max |u_H8(Z=t) - u_H8(Z=0)|    = %.2e\n', max(max(abs(U1 - U0))));
fprintf('max |u_z|                      = %.2e\n', max(abs(U(:, 3))));
fprintf('nodo 16:  Quad4 (%.6f, %.6f)   Hex8 nodo 16 (%.6f, %.6f)   Hex8 nodo %d (%.6f, %.6f)\n', ...
        U2(16, 1), U2(16, 2), U0(16, 1), U0(16, 2), 16 + nnod2, U1(16, 1), U1(16, 2));

figure('Color', 'w');
plot_deformata_H8(nodes, elements, u, 0.1);
view(0, 70);
title('Strato Mio\_20 in Hex8, deformata lineare (amp = 0.1)');
