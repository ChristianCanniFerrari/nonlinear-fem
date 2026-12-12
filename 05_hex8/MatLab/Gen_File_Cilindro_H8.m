% Cilindro spesso dell'esercizio Mio_8 (quarto di corona, raggi 5 e 10) come strato di Hex8 (spessore t = 1, u_z = 0):
% deformazione piana, pressione interna q per unita' di area iniziale (carico morto)
clear; clc;
addpath('function');

out_dir = 'Es_Cilindro_H8';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

R_in = 5.0;
R_out = 10.0;
nr = 8;                 % suddivisioni nello spessore
nt = 30;                % suddivisioni lungo l'arco
t = 1.0;                % spessore dello strato
q = 0.8;                % pressione interna
E = 3.0;                % con nu -> 0.5 si ha mu = E/(2(1 + nu)) = 1
nu = 0.4999;
tol = 1e-5;

%% 1. Mesh di Quad4 (come in Gen_File_Mio_8)
r_vec = linspace(R_in, R_out, nr + 1);
theta_vec = linspace(0, pi/2, nt + 1);
[R, THETA] = meshgrid(r_vec, theta_vec);
XY = [R(:) .* cos(THETA(:)), R(:) .* sin(THETA(:))];
nnod2 = size(XY, 1);
nodes2 = [(1:nnod2)', XY];

elements2 = zeros(nr * nt, 6);
el = 1;
for i = 1:nr
    for j = 1:nt
        n1 = j + (i - 1) * (nt + 1);       % (R_min, Theta_min)
        n2 = j + i * (nt + 1);             % (R_max, Theta_min)
        n3 = j + 1 + i * (nt + 1);         % (R_max, Theta_max)
        n4 = j + 1 + (i - 1) * (nt + 1);   % (R_min, Theta_max)
        elements2(el, :) = [el, 1, n1, n2, n3, n4];
        el = el + 1;
    end
end

%% 2. Strato di Hex8
[nodes, elements] = estrudi_Q4(nodes2, elements2, t);
nnod = size(nodes, 1);

%% 3. Carichi: pressione q sul raggio interno, forze nodali come in Gen_File_Mio_8, meta' su ciascuna faccia Z = 0, Z = t
dist = sqrt(XY(:, 1).^2 + XY(:, 2).^2);
nodi_in = find(abs(dist - R_in) < tol);
ang = atan2(XY(nodi_in, 2), XY(nodi_in, 1));
[ang, ordine] = sort(ang);
nodi_in = nodi_in(ordine);

F2 = zeros(length(nodi_in), 2);
for i = 1:length(nodi_in) - 1
    Feq = q * R_in * (ang(i + 1) - ang(i))/2 * t;      % meta' della forza dell'arco a ciascun nodo
    F2(i, :) = F2(i, :) + Feq * [cos(ang(i)), sin(ang(i))];
    F2(i + 1, :) = F2(i + 1, :) + Feq * [cos(ang(i + 1)), sin(ang(i + 1))];
end
nl = length(nodi_in);
loads = [nodi_in,          F2/2, zeros(nl, 1)
         nodi_in + nnod2,  F2/2, zeros(nl, 1)];

%% 4. Vincoli: u_z = 0 ovunque, simmetria u_y = 0 su Y = 0 e u_x = 0 su X = 0
bc = [(1:nnod)', zeros(nnod, 2), ones(nnod, 1), zeros(nnod, 3)];
bc(abs(nodes(:, 2)) < tol, 2) = 1;      % fx
bc(abs(nodes(:, 3)) < tol, 3) = 1;      % fy

kc = [1, 0, 0, 0];                      % nessuna molla
materials = [1, E, nu];

writematrix(nodes, fullfile(out_dir, 'nodes_Cilindro_H8.txt'), 'Delimiter', ' ');
writematrix(elements, fullfile(out_dir, 'elements_Cilindro_H8.txt'), 'Delimiter', ' ');
writematrix(bc, fullfile(out_dir, 'bc_Cilindro_H8.txt'), 'Delimiter', ' ');
writematrix(loads, fullfile(out_dir, 'loads_Cilindro_H8.txt'), 'Delimiter', ' ');
writematrix(kc, fullfile(out_dir, 'kc_Cilindro_H8.txt'), 'Delimiter', ' ');
writematrix(materials, fullfile(out_dir, 'materials_Cilindro_H8.txt'), 'Delimiter', ' ');

fprintf('Cilindro_H8: %d nodi, %d elementi, %d nodi caricati\n', nnod, size(elements, 1), size(loads, 1));
