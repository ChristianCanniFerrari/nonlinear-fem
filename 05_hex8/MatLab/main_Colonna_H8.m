%% Colonna in torsione con pressione follower (Bonet, Gil, Wood, par. 10.12.5)
clear; clc; close all;                          % pulizia di variabili, finestra dei comandi e figure
addpath('function');                            % cartella con le funzioni

%% 1. Lettura dei dati
nome = 'Colonna_H8';                            % nome dell'esempio
cartella = ['Es_', nome];                       % cartella dei file
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));
press = load(fullfile(cartella, ['press_', nome, '.txt']));   % facce in pressione [ID, n1..n4, p]

nel = size(elements, 1);                        % numero di elementi
nnod = size(nodes, 1);                          % numero di nodi
bvol = zeros(nel, 3);                           % nessuna forza di volume

%% 2. Vincoli, punti di Gauss, nodi da seguire
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);     % gdl liberi e vincolati (base incastrata)
[gp, gw] = Gauss(-1, 1, 2);                     % 2 punti di Gauss per direzione (volume e facce)
X_gl = reshape(nodes(:, 2:4)', [], 1);          % posizioni iniziali
x_gl = X_gl;                                    % posizioni attuali (all'inizio = iniziali)

trova = @(P) find(all(abs(nodes(:, 2:4) - P) < 1e-9, 2));   % numero del nodo di coordinate P
nodo = trova([1, 0.5, 6.5]);                    % nodo della Fig. 10.12
na = trova([1.5, 0, 7]);                        % estremo X = +1.5 della trave (per misurare la rotazione)
nb = trova([-1.5, 0, 7]);                       % estremo X = -1.5 della trave

%% 3. Parametri del Newton e del carico
tipo = 'esatta';                                % 'esatta' (8.22) oppure 'simm' (libro, 8.24)
lam_fin = 0.92;                                 % moltiplicatore di carico finale (istantanea (e) della Fig. 10.11)
istantanee = [0.16, 0.32, 0.60, 0.92];          % valori di lambda della Fig. 10.11 da salvare
dlam0 = 0.02;                                   % incremento iniziale (e massimo)
dlam_min = 1e-3;                                % incremento minimo: sotto ci si ferma
tol = 1e-9;                                     % tolleranza sul residuo relativo
maxit = 15;                                     % massimo numero di iterazioni per incremento

%% 4. Newton-Raphson con incremento dimezzato se non converge
lam = 0;                                        % carico convergente
dlam = dlam0;                                   % incremento attuale
rot = 0;                                        % rotazione cumulata della trave (rad)
ang0 = 0;                                       % angolo della trave al passo precedente
out = zeros(0, 5);                              % [lambda, u_x, |F|, giri, iterazioni] di ogni incremento
storia = {};                                    % residui di ogni incremento
deformate = {};                                 % posizioni alle istantanee

tic;
fprintf(' lambda  iter      u_x      |F|    giri\n');
while lam < lam_fin - 1e-12
    prossima = istantanee(find(istantanee > lam + 1e-12, 1));       % prossima istantanea da raggiungere
    dl = min([dlam, lam_fin - lam, prossima - lam]);                % incremento che non la scavalca
    lam_n = lam + dl;                                               % carico di prova
    x_n = x_gl;                                                     % si parte dalla configurazione convergente
    res = [];                                                       % residui delle iterazioni

    for k = 1:maxit
        [t_gl, k_gl] = forze_tangente_H8(x_n, nodes, elements, materials, kc, bvol, gp, gw);   % forze interne e K_c + K_sigma
        [fp_gl, kp_gl] = pressione_H8(x_n, press, nnod, gp, gw, lam_n, tipo);                % forze e K_p sulla geometria attuale

        R = t_gl - fp_gl;                                           % residuo R = T - F
        res(k) = norm(R(gdl_a))/norm(fp_gl(gdl_a));                 %#ok<SAGROW> residuo relativo
        if res(k) < tol || isnan(res(k))
            break;                                                  % convergenza (o divergenza)
        end

        K = k_gl + kp_gl;                                           % tangente completa K = K_c + K_sigma + K_p
        x_n(gdl_a) = x_n(gdl_a) - K(gdl_a, gdl_a)\R(gdl_a);         % correzione di Newton
    end

    if res(end) < tol                           % incremento converso: si accetta
        lam = lam_n;                                                % nuovo carico convergente
        x_gl = x_n;                                                 % nuova configurazione convergente
        storia{end + 1} = res;                                      %#ok<SAGROW> salva i residui

        x = reshape(x_gl, 3, [])';                                  % posizioni, una riga per nodo
        d = x(na, :) - x(nb, :);                                    % asse attuale della trave
        ang = atan2(d(2), d(1));                                    % suo angolo nel piano XY
        rot = rot + mod(ang - ang0 + pi, 2*pi) - pi;                % rotazione cumulata (senza salti di 2 pi)
        ang0 = ang;                                                 % angolo di riferimento per il passo dopo
        ux = x(nodo, 1) - nodes(nodo, 2);                           % spostamento u_x del nodo [1, 0.5, 6.5]
        Fn = norm(fp_gl(3*nodo - 2 : 3*nodo));                      % norma della sua forza di pressione
        out(end + 1, :) = [lam, ux, Fn, -rot/(2*pi), numel(res) - 1];   %#ok<SAGROW> giri in senso orario
        fprintf(' %6.3f  %4d  %8.4f  %7.4f  %6.2f\n', out(end, [1 5 2 3 4]));

        if any(abs(lam - istantanee) < 1e-9)
            deformate{end + 1} = x_gl;                              %#ok<SAGROW> salva l'istantanea
        end
        if numel(res) - 1 <= 5
            dlam = min(2 * dlam, dlam0);                            % converge in fretta: si riallunga il passo
        end
    else                                        % nessuna convergenza: si riprova con meta' incremento
        dlam = dl/2;
        fprintf(' lambda = %.4f: nessuna convergenza, incremento -> %.4f\n', lam_n, dlam);
        if dlam < dlam_min
            fprintf(' incremento troppo piccolo: ci si ferma a lambda = %.4f\n', lam);
            break;
        end
    end
end
fprintf('tempo %.0f s\n', toc);

%% 5. Grafici
figure('Name', 'Fig. 10.12', 'Color', 'w');
plot(out(:, 3), out(:, 2), 'o-', 'LineWidth', 1.2, 'MarkerSize', 3);  grid on;
xlabel('norma della forza nodale equivalente |F|');  ylabel('spostamento u_x');
title('Nodo [1, 0.5, 6.5]');

figure('Name', 'Rotazione della trave', 'Color', 'w');
plot(out(:, 1), out(:, 4), 'o-', 'LineWidth', 1.2, 'MarkerSize', 3);  grid on;
xlabel('\lambda');  ylabel('giri della trave');

figure('Name', 'Fig. 10.11', 'Color', 'w');
for j = 1:numel(deformate)
    subplot(1, numel(deformate), j);
    plot_deformata_H8(nodes, elements, deformate{j} - X_gl, 1);     % deformata colorata con |u|
    title(sprintf('\\lambda = %.2f', istantanee(j)));
end

plot_residuo(storia, tol);                                          % convergenza di Newton
