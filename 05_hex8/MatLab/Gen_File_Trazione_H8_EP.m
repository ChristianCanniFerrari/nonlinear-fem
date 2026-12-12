% Trazione uniassiale elastoplastica: cubo unitario 3 x 3 x 3 Hex8 con i nodi interni spostati (mesh distorta)
% vincoli di simmetria su X = 0, Y = 0, Z = 0; spostamento u_x imposto sulla faccia X = 1; le altre facce libere
clear; clc;
addpath('function');

out_dir = 'Es_Trazione_H8_EP';                  % cartella dei file di dati
if ~exist(out_dir, 'dir')
    mkdir(out_dir);                             % la crea se non esiste
end

E = 1000;                                       % modulo di Young
nu = 0.3;                                       % coefficiente di Poisson
ty0 = 20;                                       % tensione di snervamento iniziale
H = 50;                                         % modulo di incrudimento
tol = 1e-9;                                     % tolleranza per riconoscere i nodi

%% 1. Mesh: cubo unitario 3 x 3 x 3, nodi interni spostati come nel Patch_H8_NL
[nodes, elements] = mesh_H8(1, 1, 1, 3, 3, 3);                       % mesh regolare
X = nodes(:, 2:4);                                                   % coordinate dei nodi
interni = find(all(X > tol & X < 1 - tol, 2));                       % nodi interni
n = nodes(interni, 1);                                               % loro numeri
nodes(interni, 2:4) = nodes(interni, 2:4) + 0.08 * [cos(3*n), sin(5*n), cos(7*n)];   % distorsione

%% 2. Vincoli: [n, fx, fy, fz, ux, uy, uz]
nnod = size(nodes, 1);                                               % numero di nodi
X = nodes(:, 2:4);                                                   % coordinate (distorte)
bc = [(1:nnod)', zeros(nnod, 6)];                                    % una riga per nodo, tutto libero
bc(abs(X(:, 1)) < tol, 2) = 1;                                       % u_x = 0 su X = 0 (simmetria)
bc(abs(X(:, 2)) < tol, 3) = 1;                                       % u_y = 0 su Y = 0 (simmetria)
bc(abs(X(:, 3)) < tol, 4) = 1;                                       % u_z = 0 su Z = 0 (simmetria)
dx = abs(X(:, 1) - 1) < tol;                                         % nodi della faccia X = 1
bc(dx, 2) = 1;                                                       % u_x imposto su X = 1 ...
bc(dx, 5) = 1;                                                       % ... di valore 1: il main lo scala con il carico
bc = bc(any(bc(:, 2:4), 2), :);                                      % tiene solo i nodi vincolati

%% 3. Carichi, molle, materiale
loads = [1, 0, 0, 0];                                                % nessun carico: il problema e' in spostamento
kc = [1, 0, 0, 0];                                                   % nessuna molla
materials = [1, E, nu, ty0, H];                                      % [ID, E, nu, ty0, H]

writematrix(nodes, fullfile(out_dir, 'nodes_Trazione_H8_EP.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Trazione_H8_EP.txt'), 'Delimiter', ' ');
writematrix(bc, fullfile(out_dir, 'bc_Trazione_H8_EP.txt'), 'Delimiter', ' ');
writematrix(loads, fullfile(out_dir, 'loads_Trazione_H8_EP.txt'), 'Delimiter', ' ');
writematrix(kc, fullfile(out_dir, 'kc_Trazione_H8_EP.txt'), 'Delimiter', ' ');
writematrix(materials, fullfile(out_dir, 'materials_Trazione_H8_EP.txt'), 'Delimiter', ' ');

fprintf('Trazione_H8_EP: %d nodi, %d elementi, %d nodi vincolati\n', nnod, size(elements, 1), size(bc, 1));
