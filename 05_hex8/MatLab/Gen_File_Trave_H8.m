clear; clc; close all;
addpath('function');
out_dir = 'Es_Flessione_Hex8';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

%% 1. Parametri Geometrici e Controllo Mesh
Lx = 20;
Ly = 10;
L_mesh = 1; % Imposta a 10 per la mesh grossolana (2 elementi), riduci per raffinare

% Calcolo del numero di suddivisioni
nx = round(Lx / L_mesh);
ny = round(Ly / L_mesh);

%% 2. Generazione Nodi (Griglia Strutturata)
x_vec = linspace(0, Lx, nx + 1);
y_vec = linspace(0, Ly, ny + 1);
[X, Y] = meshgrid(x_vec, y_vec);

nodes_coords = [X(:), Y(:)];
nnod = size(nodes_coords, 1);

% Matrice Nodi: [ID_Nodo, X, Y]
nodes = [(1:nnod)', nodes_coords];

%% 3. Generazione Elementi Quad4 (Mappatura Algebrica CCW)
nel = nx * ny;
connet = zeros(nel, 4);
el_id = 1;

% Scansione colonna per colonna per coerenza con l'appiattimento di meshgrid
for c = 1:nx
    for r = 1:ny
        % Indici topologici basati sulla struttura a griglia (ny+1 nodi per colonna)
        n1 = r + (c - 1) * (ny + 1);       % Bottom-Left
        n2 = r + c * (ny + 1);             % Bottom-Right
        n3 = r + 1 + c * (ny + 1);         % Top-Right
        n4 = r + 1 + (c - 1) * (ny + 1);   % Top-Left
        
        connet(el_id, :) = [n1, n2, n3, n4];
        el_id = el_id + 1;
    end
end

% Matrice Elementi: [ID_El, ID_Mat, N1, N2, N3, N4]
elements = [(1:nel)', ones(nel, 1), connet];

%% 4. Plot Topologico Dinamico
figure('Name', 'Patch Test - Mesh Quad4', 'Color', 'w');
patch('Faces', connet, 'Vertices', nodes_coords, ...
      'FaceColor', 'none', 'EdgeColor', 'k', 'LineWidth', 1.2);
hold on; axis equal; grid on;

% Stampa ID Nodi
plot(nodes_coords(:,1), nodes_coords(:,2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 4);
for i = 1:nnod
    text(nodes_coords(i,1) + 0.2, nodes_coords(i,2) + 0.2, num2str(i), ...
        'Color', 'r', 'FontSize', 8, 'FontWeight', 'bold');
end

% Stampa ID Elementi
centroids_x = mean(nodes_coords(connet, 1), 2);
centroids_y = mean(nodes_coords(connet, 2), 2);
for i = 1:nel
    text(centroids_x(i), centroids_y(i), num2str(i), ...
        'Color', 'b', 'FontSize', 8, 'HorizontalAlignment', 'center');
end

title(sprintf('Mesh: %d Nodi, %d Elementi Quad4 (L_{mesh} = %g)', nnod, nel, L_mesh));
xlabel('x [m]'); ylabel('y [m]');



%% 3.1   Da questo punto in poi chiamiamo:
% nodes2        [ID, X, Y]
% elements2     [ID, mat, n1 ... n4]
nodes2 = nodes;
elements2 = elements;

nnod2 = size(nodes2, 1);    % Numero di nodi nel 2D

t = 1;    % Spessore di estrusione in z

% Estrude le coordinate 2D di t
[nodes, elements] = estrudi_Q4(nodes2, elements2, t);  
nnod = size(nodes, 1);      % Numero di nodi totale dopo l'estrusione

% elements  [ID, mat,  n1 ... n8]
% Prima la faccia sotto in senso antiorario
% Poi la faccia sopra in senso antiorario
% Questo garantisce che il detJ > 0





%% 5. Scrittura File
writematrix(nodes, fullfile(out_dir, 'nodes_Flessione_Hex8.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Flessione_Hex8.txt'), 'Delimiter', ' ');


%% -----------------------------------------------------------------------
%%                             'loads.txt'
%% -----------------------------------------------------------------------
q_star = 10;
tol = 1e-5;
nodi_dx_idx = find(abs(nodes_coords(:, 1) - Lx) < tol);
[y_dx, sort_idx] = sort(nodes_coords(nodi_dx_idx, 2));
nodi_dx = nodi_dx_idx(sort_idx);

Fx = zeros(length(nodi_dx), 1);
Fy = zeros(length(nodi_dx), 1);

q_fun = @(y) q_star * ((y - (Ly/2))/(Ly/2));

for i = 1:(length(nodi_dx) - 1)
    y1 = y_dx(i);
    y2 = y_dx(i + 1);

    Lel = y2 - y1;

    q1 = q_fun(y1);
    q2 = q_fun(y2);

    f1 = (Lel/6) * (2*q1 + q2);
    f2 = (Lel/6) * (q1 + 2*q2);

    Fx(i) = Fx(i) + f1;
    Fx(i + 1) = Fx(i + 1) + f2;
end


% Aggiungiamo la coordinata z, e moltiplichiamo per lo spessore t
nl = length(nodi_dx);   % Numero di nodi a destra
loads = [nodi_dx,         t * Fx/2,        t * Fy/2,          zeros(nl, 1)
         nodi_dx + nnod2, t * Fx/2,        t * Fy/2,          zeros(nl, 1) ];
writematrix(loads, fullfile(out_dir, 'loads_Flessione_Hex8.txt'), 'Delimiter', ' ');


%% -----------------------------------------------------------------------
%%                             'materials.txt'
%% -----------------------------------------------------------------------
E = 1000;
nu = 0.3;
materials = [1, E, nu];
writematrix(materials, fullfile(out_dir, 'materials_Flessione_Hex8.txt'), 'Delimiter', ' ');

%% -----------------------------------------------------------------------
%%                             'bc.txt'
%% -----------------------------------------------------------------------

bc = [(1:nnod)',   zeros(nnod, 2), ones(nnod, 1),  zeros(nnod, 3)];
bc(abs(nodes(:, 2)) < tol, 2) = 1;                           % ux = 0   su  X = 0
origine = abs(nodes(:, 2)) < tol & abs(nodes(:, 3)) < tol;
bc(origine, 3) = 1;
writematrix(bc, fullfile(out_dir, 'bc_Flessione_Hex8.txt'), 'Delimiter', ' ');


%% -----------------------------------------------------------------------
%%                             'kc.txt'
%% -----------------------------------------------------------------------

kc = [1, 0, 0, 0];
writematrix(kc, fullfile(out_dir, 'kc_Flessione_Hex8.txt'), 'Delimiter', ' ');