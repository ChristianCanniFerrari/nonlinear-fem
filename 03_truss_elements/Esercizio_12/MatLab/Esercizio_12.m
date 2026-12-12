%% Esercizio 12 - Mensola a traliccio con carico trasversale (slide)
clear; clc; close all;
addpath('Funzioni');
%% 1. Lettura dei dati
nome = 'Mensola';
cartella = fullfile('dati', nome);
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
ndim = size(nodes, 2) - 1;                     % dimensione del problema
nnod = size(nodes, 1);                         % numero di nodi
%% 2. Carichi, vincoli, configurazione iniziale
f_gl = carichi(loads, ndim, nnod);             % P = lam*P_ref, lam = P*L^2/EI
[gdl_a, gdl_v, u_v] = vincoli(bc, ndim, nnod); % gdl liberi e vincolati
X_gl = reshape(nodes(:, 2:end)', [], 1);       % [x1, y1, x2, y2, ...]
x_gl = X_gl;                                   % configurazione attuale iniziale
x_gl(gdl_v) = X_gl(gdl_v) + u_v;               % spostamenti imposti
Lt = max(nodes(:, 2)) - min(nodes(:, 2));      % luce della mensola
dlam = 0.2;                                    % incremento di lambda
lamfin = 10;                                   % lambda finale
tol = 1e-7;                                    % tolleranza
%% 3. Newton-Raphson a incrementi di carico
out = [0, 0, 0];                               % lam,  v/L,  u/L
fprintf(' P*L^2/EI  iter     v/L      u/L   lineare   |R|/|F| alle iterazioni\n');
for lam = dlam:dlam:lamfin                     % lam = dlam, 2*dlam, ..., lamfin
    res = [];                                  % storia del residuo
    for k = 1:30
        [t_gl, k_gl] = forze_tangente(x_gl, X_gl, elements, ndim);
        R = t_gl - lam*f_gl;                                        % residuo
        res(k) = norm(R(gdl_a))/norm(lam*f_gl);                     %#ok<SAGROW>
        if res(k) < tol, break; end                                 % convergenza
        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);    % passo di Newton
    end
    node_loaded = loads(:, 1);
    u = x_gl - X_gl;
    v = -mean(u(ndim*node_loaded));            % abbassamento della punta
    w = -mean(u(ndim*node_loaded - 1));        % spostamento verso l'incastro
    out(end + 1, :) = [lam, v/Lt, w/Lt];       %#ok<SAGROW>
    if abs(lam - round(lam)) < tol || lam == dlam
        fprintf(' %7.1f %5d %9.4f %8.4f %8.4f  ', lam, k-1, v/Lt, w/Lt, lam/3);
        fprintf(' %.0e', res);  fprintf('\n');
    end
    if res(k) >= tol
        fprintf(' Nessuna convergenza a PL^2/EI = %.1f\n', lam);  break
    end
end
%% 4. Curva carico-spostamento e deformata finale
figure;
plot(out(:, 2), out(:, 1), '-', out(:, 3), out(:, 1), '--', 'LineWidth', 2);
grid on;  xlabel('spostamento della punta / L');  ylabel('PL^2/EI');
legend('v (trasversale)', 'u (assiale)');
figure;
plot_deformata(nodes, elements, x_gl - X_gl, 1);
