%% Trazione uniassiale elastoplastica con il Hex8 mean dilatation: carico, scarico e snervamento in compressione
clear; clc; close all;                          % pulizia di variabili, finestra dei comandi e figure
addpath('function');                            % cartella con le funzioni

%% 1. Lettura dei dati
nome = 'Trazione_H8_EP';                        % nome dell'esempio
cartella = ['Es_', nome];                       % cartella dei file
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);                        % numero di elementi
nnod = size(nodes, 1);                          % numero di nodi
bvol = zeros(nel, 3);                           % nessuna forza di volume
E = materials(1, 2);                            % modulo di Young
ty0 = materials(1, 4);                          % tensione di snervamento iniziale
H = materials(1, 5);                            % modulo di incrudimento

%% 2. Carichi, vincoli, punti di Gauss, stato iniziale
f_gl = carichi_H8(loads, nnod);                 % carichi nodali (nulli)
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);     % gdl liberi, vincolati e spostamenti imposti (1 sulla faccia X = 1)
[gp, gw] = Gauss(-1, 1, 2);                     % 2 punti di Gauss per direzione
X_gl = reshape(nodes(:, 2:4)', [], 1);          % posizioni iniziali
x_gl = X_gl;                                    % posizioni attuali (all'inizio = iniziali)

invCp_gl = repmat(eye(3), 1, 1, 8, nel);        % C_p^-1 = I in tutti i punti di Gauss (materiale vergine)
ep_gl = zeros(8, nel);                          % deformazione plastica equivalente nulla

gdl_dx = 3 * find(abs(nodes(:, 2) - 1) < 1e-9) - 2;   % gdl u_x dei nodi della faccia X = 1 (per la reazione)

%% 3. Storia di carico: ln(lambda_1) imposto sulla faccia X = 1
eps_v = [0.02:0.02:0.30, 0.28:-0.02:0.10];     % carico fino a 0.30, poi scarico fino a 0.10
nincr = numel(eps_v);                           % numero di incrementi
tol = 1e-10;                                    % tolleranza sul residuo
maxit = 30;                                     % massimo numero di iterazioni
tau_fe = zeros(nincr, 1);                       % tau_11 calcolata
ep_fe = zeros(nincr, 1);                        % deformazione plastica equivalente calcolata
storia = cell(nincr, 1);                        % residui di ogni incremento

%% 4. Newton-Raphson (Box 3.2): lo stato si aggiorna solo a convergenza
for n = 1:nincr

    x_gl(gdl_v) = X_gl(gdl_v) + (exp(eps_v(n)) - 1) * u_v;    % u_x = lambda_1 - 1 sulla faccia X = 1, 0 sulle altre

    res = [];                                   % residui delle iterazioni
    for k = 1:maxit
        [t_gl, k_gl, fv_gl, invCp_n, ep_n] = ...                                           % sempre con lo stato del passo n
            forze_tangente_H8_EP(x_gl, nodes, elements, materials, kc, bvol, gp, gw, invCp_gl, ep_gl);

        R = t_gl - (f_gl + fv_gl);                                                         % residuo
        res(k) = norm(R(gdl_a))/norm([f_gl(gdl_a) + fv_gl(gdl_a); t_gl(gdl_v)]);           %#ok<SAGROW> residuo relativo

        if res(k) < tol
            break;                              % incremento converso
        end

        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);                           % correzione di Newton
    end

    invCp_gl = invCp_n;                         % a convergenza lo stato aggiornato diventa quello del passo n + 1
    ep_gl = ep_n;                               % idem per la deformazione plastica equivalente
    storia{n} = res;                            % salva i residui

    tau_fe(n) = exp(eps_v(n)) * sum(t_gl(gdl_dx));   % tau_11 = J sigma_11 = lambda_1 * forza / area iniziale (= 1)
    ep_fe(n) = mean(ep_gl(:));                  % deformazione plastica equivalente media
end

%% 5. Soluzione esatta: l'asta del capitolo 3 (Box 3.1) con eps = ln(lambda_1)
[tau_es, ep_es] = trazione_esatta(eps_v, E, ty0, H);

fprintf('\n incr   ln(lam1)   tau11 Hex8   tau11 esatto   ep Hex8    ep esatto   iter\n');
for n = 1:nincr
    fprintf(' %4d   %7.3f   %10.5f   %10.5f   %9.6f   %9.6f   %3d\n', ...
            n, eps_v(n), tau_fe(n), tau_es(n), ep_fe(n), ep_es(n), numel(storia{n}) - 1);   % una riga per incremento
end
fprintf('\n ep finale: da %.6f a %.6f nei %d punti di Gauss (esatto %.6f)\n', ...
        min(ep_gl(:)), max(ep_gl(:)), numel(ep_gl), ep_es(end));        % stesso valore in tutti i punti

%% 6. Grafici
figure('Name', 'Curva tensione-deformazione', 'Color', 'w');
plot([0, eps_v], [0; tau_es], 'k-', 'LineWidth', 1.5); hold on;     % soluzione esatta
plot([0, eps_v], [0; tau_fe], 'o', 'LineWidth', 1.5);               % Hex8
grid on;  xlabel('\epsilon = ln \lambda_1');  ylabel('\tau_{11}');
legend('esatta (asta, Box 3.1)', 'Hex8 elastoplastico', 'Location', 'west');
title(sprintf('Trazione uniassiale: E = %g, \\tau_{y0} = %g, H = %g', E, ty0, H));

figure('Name', 'Deformata', 'Color', 'w');
plot_deformata_H8(nodes, elements, x_gl - X_gl, 1);                 % mesh distorta nella configurazione finale
title('Configurazione finale');

plot_residuo(storia, tol);                                          % convergenza di Newton


%% Soluzione esatta: return mapping dell'asta (Box 3.1) applicato a eps = ln(lambda_1)
function[tau, epb] = trazione_esatta(eps_v, E, ty0, H)
tau = zeros(numel(eps_v), 1);                   % tensioni
epb = zeros(numel(eps_v), 1);                   % deformazione plastica equivalente
ep_p = 0;                                       % deformazione plastica
ep_b = 0;                                       % deformazione plastica accumulata
for n = 1:numel(eps_v)
    t_tr = E * (eps_v(n) - ep_p);               % tensione di prova
    f = abs(t_tr) - (ty0 + H * ep_b);           % funzione di snervamento di prova
    dg = max(f, 0)/(E + H);                     % moltiplicatore plastico (0 se elastico)
    ep_p = ep_p + dg * sign(t_tr);              % aggiorna la deformazione plastica
    ep_b = ep_b + dg;                           % aggiorna la deformazione plastica accumulata
    tau(n) = t_tr - E * dg * sign(t_tr);        % tensione corretta
    epb(n) = ep_b;                              % salva la deformazione plastica accumulata
end
end
