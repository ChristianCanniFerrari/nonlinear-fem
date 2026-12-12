clear; clc; close all;
out_dir = 'Es_Quad4_Rettangolo_NL';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

%% 1. Parametri Geometrici e di Discretizzazione
L = 1.0;            % Lunghezza caratteristica
L_tot = 5 * L;      % Base del dominio
H_tot = 2 * L;      % Altezza del dominio

% Parametri di raffinamento mesh (modificali per infittire)
nx = 50;             % Numero di elementi lungo la base
ny = 20;             % Numero di elementi lungo l'altezza

E = 20e3;
nu = 0.3;

%% 2. Generazione Nodi (Mappatura Cartesiana)
% Creazione dei vettori coordinate
x_vec = linspace(0, L_tot, nx + 1);
y_vec = linspace(0, H_tot, ny + 1);

% meshgrid dispone x_vec sulle righe e y_vec sulle colonne. 
% Trasponendo, forziamo l'ordinamento desiderato: prima varia X, poi Y.
[X, Y] = meshgrid(x_vec, y_vec);
X = X'; 
Y = Y';

nodes_coords = [X(:), Y(:)];
nnod = size(nodes_coords, 1);

% Matrice Nodi: [ID_Nodo, X, Y]
nodes = [(1:nnod)', nodes_coords];
writematrix(nodes, fullfile(out_dir, 'nodes_Quad4_Rettangolo_NL.txt'), 'Delimiter', ' ');

%% 3. Generazione Elementi Quad4 (Connettivita' Rigorosa CCW)
nel = nx * ny;
elements = zeros(nel, 6);
el_id = 1;

for j = 1:ny
    for i = 1:nx
        % Calcolo degli ID nodali basato sulla topologia a griglia
        % i = indice colonna (X), j = indice riga (Y)
        n1 = i + (j - 1) * (nx + 1);       % Bottom-Left
        n2 = i + 1 + (j - 1) * (nx + 1);   % Bottom-Right
        n3 = i + 1 + j * (nx + 1);         % Top-Right
        n4 = i + j * (nx + 1);             % Top-Left
        
        % Matrice Elementi: [ID_El, ID_Mat, N1, N2, N3, N4]
        elements(el_id, :) = [el_id, 1, n1, n2, n3, n4];
        el_id = el_id + 1;
    end
end
writematrix(elements, fullfile(out_dir, 'elements_Quad4_Rettangolo_NL.txt'), 'Delimiter', ' ');

%% 4. Analisi Topologica e Filtraggio Bordi per Carichi/Vincoli
tol = 1e-5;

% Estrazione topologica dei bordi (utile per impostare bc.txt e loads.txt)
nodi_sx   = nodes(abs(nodes(:, 2) - 0) < tol, 1);       % x = 0
nodi_dx   = nodes(abs(nodes(:, 2) - L_tot) < tol, 1);   % x = 5L
nodi_base = nodes(abs(nodes(:, 3) - 0) < tol, 1);       % y = 0
nodi_top  = nodes(abs(nodes(:, 3) - H_tot) < tol, 1);   % y = 2L

% Plot di verifica
figure('Name', 'Generatore Mesh Quad4', 'Color', 'w');
connet = elements(:, 3:6);
patch('Faces', connet, 'Vertices', nodes_coords, ...
      'FaceColor', 'none', 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 1.0);
hold on; axis equal; grid on;

% Stampa ID nodi ed elementi per verifica
for i = 1:nnod
    text(nodes(i,2) + 0.05*L, nodes(i,3) + 0.05*L, num2str(nodes(i,1)), 'Color', 'k', 'FontWeight', 'bold', 'FontSize', 8);
end
for i = 1:nel
    % Calcolo baricentro elemento per posizionare il testo
    xc = mean(nodes_coords(connet(i,:), 1));
    yc = mean(nodes_coords(connet(i,:), 2));
    text(xc, yc, sprintf('(%d)', elements(i,1)), 'Color', 'r', 'FontSize', 9, 'HorizontalAlignment', 'center');
end

% Evidenziazione bordo destro (per il carico farfalla q*)
plot(nodes_coords(nodi_dx, 1), nodes_coords(nodi_dx, 2), 'mo', 'MarkerFaceColor', 'm');

title(sprintf('Mesh Quad4 Parametrizzata: %d Nodi, %d Elementi (nx=%d, ny=%d)', nnod, nel, nx, ny));
xlabel('X'); ylabel('Y');



q_star = 1e2;
kc = 1e3;
F = 1e2;

nodi_dx_tot = find(abs(nodes(:, 2) - L_tot) < tol);
[y_dx, sort_idx] = sort(nodes_coords(nodi_dx_tot, 2));
nodi_dx = nodi_dx_tot(sort_idx);

Fx = zeros(length(nodi_dx), 1);
Fy = zeros(length(nodi_dx), 1);

q_fun = @(y) q_star * ((y - (H_tot/2))/ ((H_tot/2)));

for i = 1:(length(nodi_dx) - 1)
    y1 = y_dx(i);
    y2 = y_dx(i + 1);

    Leq = y2 - y1;

    q1 = q_fun(y1);
    q2 = q_fun(y2);

    f1 = (Leq/6) * (2*q1 + q2);
    f2 = (Leq/6) * (q1 + 2*q2);

    Fx(i) = Fx(i) + f1;
    Fx(i + 1) = Fx(i + 1) + f2;
end

loads = [nodi_dx, Fx, Fy];
writematrix(loads, fullfile(out_dir, 'loads_Quad4_Rettangolo_NL.txt'), 'Delimiter', ' ');



nodi_sx_tot = find(abs(nodes(:, 2) - 0) < tol);
nodi_base_tot = find(abs(nodes(:, 3) - 0) < tol);

origin_node = find(abs(nodes(:, 2) - 0) < tol & abs(nodes(:, 3) - 0) < tol);
num_origin_node = length(origin_node);

nodi_sx = setdiff(nodi_sx_tot, origin_node);
nodi_base = setdiff(nodi_base_tot, origin_node);
num_nodi_sx = length(nodi_sx);
num_nodi_base = length(nodi_base);

bc = [origin_node, ones(num_origin_node, 1), ones(num_origin_node, 1),   zeros(num_origin_node, 1),  zeros(num_origin_node, 1)
      nodi_sx, ones(num_nodi_sx, 1), zeros(num_nodi_sx, 1),   zeros(num_nodi_sx, 1),  zeros(num_nodi_sx, 1)
     ];
writematrix(bc, fullfile(out_dir, 'bc_Quad4_Rettangolo_NL.txt'), 'Delimiter', ' ');



nodi_kc = [2    0    kc
           3    0    kc];
writematrix(nodi_kc, fullfile(out_dir, 'kc_Quad4_Rettangolo_NL.txt'), 'Delimiter', ' ');

materials = [1, E, nu];
writematrix(materials, fullfile(out_dir, 'materials_Quad4_Rettangolo_NL.txt'), 'Delimiter', ' ');




