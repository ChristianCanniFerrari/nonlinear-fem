%% Esercizio Mio_20 con il Quad4 a deformazioni finite
clear; clc; close all;
addpath('function');

%% 1. Lettura dei dati
nome = 'Mio_20_NL';
cartella = ['Es_', nome];

elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);
nnod = size(nodes, 1);

%% 2. Forze di volume per elemento (come nel main lineare)
bvol = zeros(nel, 2);
bvol([5, 7], 1) = 20;                           % elementi 5 e 7: bx = 20
bvol(6, 2) = -20;                               % elemento 6:     by = -20

%% 3. Carichi nodali, vincoli, punti di Gauss
f_gl = carichi(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);

X_gl = reshape(nodes(:, 2:3)', [], 1);          % configurazione iniziale [x1 y1 x2 y2 ...]
x_gl = X_gl;                                    % configurazione attuale

%% 4. Newton-Raphson a incrementi di carico
dlam = 0.1;  
nincr = 10;  
tol = 1e-8;  
maxit = 30;
nodo_c = 16;                                    % nodo di controllo

out = zeros(nincr + 1, 3);                      % lam, ux, uy del nodo di controllo

fprintf(' lam  iter      ux16       uy16    |R|/|F| alle iterazioni\n');
for n = 1:nincr

    lam = n*dlam;
    x_gl(gdl_v) = X_gl(gdl_v) + lam*u_v;        % spostamenti imposti dell'incremento

    res = [];

    for k = 1:maxit
        [t_gl, k_gl, fv_gl] = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw);

        R = t_gl - lam*(f_gl + fv_gl);                                      % residuo

        res(k) = norm(R(gdl_a))/norm([lam*(f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]);  %#ok<SAGROW>
       
        if res(k) < tol
            break; 
        end

        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);         % passo di Newton
    end

    u = x_gl - X_gl;

    out(n + 1, :) = [lam, u(2*nodo_c - 1), u(2*nodo_c)];

    fprintf('%4.1f %5d %10.5f %10.5f  ', lam, k-1, u(2*nodo_c - 1), u(2*nodo_c));
    fprintf(' %.0e', res);  fprintf('\n');

    if res(k) >= tol
        fprintf(' Nessuna convergenza a lam = %.2f\n', lam);  break
    end
end

%% 5. Spostamenti e reazioni finali (come nel main lineare)
ux = u(1:2:end);
uy = u(2:2:end);

fprintf('----------------------------------------------------------------\n');
fprintf('  \t\t  ux  \t\t   uy  \n');
fprintf('----------------------------------------------------------------\n');
for i = 1:nnod
    fprintf('  %4d   %15.6e  %15.6e \n', i, ux(i), uy(i));
end

Rx = R(1:2:end);                          
Ry = R(2:2:end);
nodi_vinc = bc(:, 1)';

fprintf('----------------------------------------------------------------\n');
fprintf('  \t\t  Rx  \t\t   Ry  \n');
fprintf('----------------------------------------------------------------\n');
for i = nodi_vinc
    fprintf('  %4d   %15.6e  %15.6e \n', i, Rx(i), Ry(i));
end

%% 6. Curva carico-spostamento e deformata
figure('Name', 'Curva carico-spostamento', 'Color', 'w');
plot(out(:, 3), out(:, 1), 'o-', out(:, 2), out(:, 1), 's--', 'LineWidth', 1.5);
grid on;  xlabel('spostamento');  ylabel('\lambda');
legend('u_y nodo 16', 'u_x nodo 16', 'Location', 'best');

figure('Name', 'Deformata', 'Color', 'w');
plot_deformata_Q4(nodes, elements, u, 1);
