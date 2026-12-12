% Colonna in torsione (Bonet, Gil, Wood, par. 10.12.5): colonna 1 x 1 x 6 con una trave 3 x 1 x 1 in sommita'
% 576 Hex8 di lato 0.25, base Z = 0 incastrata, pressione follower di compressione su meta' delle due facce
% laterali della trave: {0 <= X <= 1.5, Y = 0.5, Z >= 6} e {-1.5 <= X <= 0, Y = -0.5, Z >= 6}
clear; clc;
addpath('function');

out_dir = 'Es_Colonna_H8';                      % cartella dei file di dati
if ~exist(out_dir, 'dir')
    mkdir(out_dir);                             % la crea se non esiste
end

E = 250;                                        % modulo di Young
nu = 0.25;                                      % coefficiente di Poisson (mu = lambda = 100)
p = 20;                                         % pressione nominale (il 100 del testo non torna con le figure del libro: esercizio 26)
tol = 1e-9;                                     % tolleranza per riconoscere i nodi

%% 1. Mesh: griglia 12 x 4 x 28 del parallelepipedo che contiene la T, poi si tengono solo colonna e trave
[nodes, elements] = mesh_H8(3, 1, 7, 12, 4, 28);                     % [0,3] x [0,1] x [0,7], elementi di lato 0.25
nodes(:, 2:3) = nodes(:, 2:3) - [1.5, 0.5];                          % centra: X in [-1.5,1.5], Y in [-0.5,0.5]

nel = size(elements, 1);                                             % elementi della griglia
Xc = zeros(nel, 3);                                                  % baricentri degli elementi
for i = 1:nel
    Xc(i, :) = mean(nodes(elements(i, 3:10), 2:4), 1);               % media delle coordinate dei suoi 8 nodi
end
tieni = Xc(:, 3) > 6 | abs(Xc(:, 1)) < 0.5;                          % trave (Z > 6) oppure colonna (|X| < 0.5)
elements = elements(tieni, :);                                       % 192 + 384 = 576 elementi

usati = unique(elements(:, 3:10));                                   % nodi che appartengono a qualche elemento
nuovo = zeros(size(nodes, 1), 1);                                    % vecchio numero -> nuovo numero
nuovo(usati) = 1:numel(usati);                                       % numerazione consecutiva
nodes = [(1:numel(usati))', nodes(usati, 2:4)];                      % 925 nodi
nel = size(elements, 1);                                             % numero di elementi
elements = [(1:nel)', ones(nel, 1), nuovo(elements(:, 3:10))];       % [ID, materiale, 8 nodi]

%% 2. Facce in pressione: [ID, n1, n2, n3, n4, p], nodi in senso antiorario visti dall'esterno
press = zeros(0, 5);                                                 % elenco delle facce caricate
for i = 1:nel
    node_el = elements(i, 3:10);                                     % nodi dell'elemento
    Xe = nodes(node_el, 2:4);                                        % loro coordinate
    c = mean(Xe, 1);                                                 % baricentro
    if c(3) > 6 && c(1) > 0 && all(abs(Xe([3 4 7 8], 2) - 0.5) < tol)        % faccia Y = +0.5 della trave, X > 0
        press(end + 1, :) = [node_el([4 8 7 3]), p];                 %#ok<SAGROW> normale uscente +Y
    elseif c(3) > 6 && c(1) < 0 && all(abs(Xe([1 2 5 6], 2) + 0.5) < tol)    % faccia Y = -0.5 della trave, X < 0
        press(end + 1, :) = [node_el([1 2 6 5]), p];                 %#ok<SAGROW> normale uscente -Y
    end
end
press = [(1:size(press, 1))', press];                                % 48 facce

%% 3. Vincoli, carichi, molle, materiale
base = find(abs(nodes(:, 4)) < tol);                                 % nodi della base Z = 0
bc = [base, ones(numel(base), 3), zeros(numel(base), 3)];            % incastro: u = 0
loads = [1, 0, 0, 0];                                                % nessun carico nodale: solo pressione
kc = [1, 0, 0, 0];                                                   % nessuna molla
materials = [1, E, nu];                                              % [ID, E, nu]

writematrix(nodes, fullfile(out_dir, 'nodes_Colonna_H8.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Colonna_H8.txt'), 'Delimiter', ' ');
writematrix(bc, fullfile(out_dir, 'bc_Colonna_H8.txt'), 'Delimiter', ' ');
writematrix(loads, fullfile(out_dir, 'loads_Colonna_H8.txt'), 'Delimiter', ' ');
writematrix(kc, fullfile(out_dir, 'kc_Colonna_H8.txt'), 'Delimiter', ' ');
writematrix(materials, fullfile(out_dir, 'materials_Colonna_H8.txt'), 'Delimiter', ' ');
writematrix(press, fullfile(out_dir, 'press_Colonna_H8.txt'), 'Delimiter', ' ');

fprintf('Colonna_H8: %d nodi, %d elementi, %d facce in pressione, %d nodi incastrati\n', ...
        size(nodes, 1), nel, size(press, 1), numel(base));
