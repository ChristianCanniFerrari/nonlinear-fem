%% Trave in flessione H8 - Analisi della convergenza, Hex8 standard e mean dilatation (lineare)
clear; clc; close all;                 % pulizia di variabili, finestra dei comandi e figure
addpath('function');                   % cartella con le funzioni dell'elemento

%% 1. Dati del problema (come nel Gen_File_Trave_H8)
Lx = 20;                               % lunghezza della trave
Ly = 10;                               % altezza della trave
t = 1;                                 % spessore dello strato
q = 10;                                % valore massimo del carico lineare sul bordo destro
E = 1000;                              % modulo di Young
c = Ly/2;                              % distanza dell'asse neutro dal bordo inferiore

L_v = [2 1 0.5 0.25];                  % lati degli elementi: ogni volta la mesh si dimezza
nu_v = [0.3 0.4999];                   % materiale comprimibile e quasi incomprimibile

[gp, gw] = Gauss(-1, 1, 2);            % 2 punti di Gauss per direzione

rap = zeros(numel(L_v), 2, 2);         % rapporti numerico/esatto: (mesh, nu, elemento)
nel_v = zeros(numel(L_v), 1);          % numero di elementi di ogni mesh

%% 2. Ciclo sulle mesh
for i = 1:numel(L_v)
    % Dati della mesh i (nu provvisorio, si cambia dopo)
    [nodes, elements, bc, loads, kc, materials] = dati_Flessione_H8(Lx, Ly, L_v(i), t, q, E, nu_v(1));

    nel = size(elements, 1);           % numero di elementi
    nnod = size(nodes, 1);             % numero di nodi
    nel_v(i) = nel;                    % lo salva per la tabella
    bvol = zeros(nel, 3);              % nessuna forza di volume

    f_gl = carichi_H8(loads, nnod);                    % vettore dei carichi nodali
    [gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);        % gradi di liberta' liberi e vincolati
    X_gl = reshape(nodes(:, 2:4)', [], 1);             % posizioni iniziali [X1 Y1 Z1 X2 ...]
    nodi_dx = find(abs(nodes(:, 2) - Lx) < 1e-6);      % nodi del bordo destro, su tutte e due le facce

    % Ciclo sui coefficienti di Poisson
    for j = 1:numel(nu_v)
        nu = nu_v(j);                  % coefficiente di Poisson di questo giro
        materials(:, 3) = nu;          % lo inserisce nel materiale

        % Soluzione esatta della flessione pura (deformazione piana) nei nodi del bordo destro
        Ep  = E/(1 - nu^2);                            % modulo in deformazione piana
        nup = nu/(1 - nu);                             % Poisson in deformazione piana
        uy_es = -q/(2*c*Ep) * (Lx^2 + nup*(nodes(nodi_dx, 3) - c).^2) + q*nup*c/(2*Ep);   % u_y esatto (u_y = 0 nell'origine)

        % Ciclo sui due elementi
        for md = [0 1]
            [~, k0] = forze_tangente_H8_MD(X_gl, nodes, elements, materials, kc, bvol, gp, gw, md);  % rigidezza in x = X (lineare)
            u = zeros(3 * nnod, 1);                    % spostamenti di tutti i gradi di liberta'
            u(gdl_a) = k0(gdl_a, gdl_a)\f_gl(gdl_a);   % soluzione del sistema lineare
            U = reshape(u, 3, [])';                    % una riga per nodo: [ux uy uz]
            rap(i, j, md + 1) = mean(U(nodi_dx, 2))/mean(uy_es);   % freccia media numerica / esatta
        end
    end
end

err = abs(rap - 1);                    % errore relativo sulla freccia media

%% 3. Tabelle
fprintf('\n RAPPORTO u_y numerico / esatto (bordo destro)\n');
fprintf(' L_mesh   nel    nu=%.4f std  nu=%.4f md   nu=%.4f std  nu=%.4f md\n', nu_v(1), nu_v(1), nu_v(2), nu_v(2));
for i = 1:numel(L_v)
    fprintf(' %6.3f  %5d   %10.4f   %10.4f    %10.4f   %10.4f\n', L_v(i), nel_v(i), ...
            rap(i, 1, 1), rap(i, 1, 2), rap(i, 2, 1), rap(i, 2, 2));   % una riga per mesh
end

fprintf('\n ORDINE DI CONVERGENZA  p = log2(err(h)/err(h/2))\n');
fprintf('    da -> a        nu=%.4f std  nu=%.4f md   nu=%.4f std  nu=%.4f md\n', nu_v(1), nu_v(1), nu_v(2), nu_v(2));
for i = 1:numel(L_v) - 1
    p = log2(err(i, :, :)./err(i + 1, :, :));          % rapporto tra errori di due mesh successive (h -> h/2)
    fprintf(' %5.3f -> %5.3f   %10.2f   %10.2f    %10.2f   %10.2f\n', L_v(i), L_v(i + 1), p(1, 1, 1), p(1, 1, 2), p(1, 2, 1), p(1, 2, 2));
end

%% 4. Grafico di convergenza
figure('Name', 'Convergenza', 'Color', 'w');
loglog(L_v, err(:, 1, 1), 'o-', 'LineWidth', 2); hold on;     % nu = 0.3, standard
loglog(L_v, err(:, 1, 2), 's-', 'LineWidth', 2);              % nu = 0.3, mean dilatation
loglog(L_v, err(:, 2, 1), 'o--', 'LineWidth', 2);             % nu = 0.4999, standard
loglog(L_v, err(:, 2, 2), 's--', 'LineWidth', 2);             % nu = 0.4999, mean dilatation
loglog(L_v, err(end, 1, 2) * (L_v/L_v(end)).^2, 'k:', 'LineWidth', 1.5);   % retta di pendenza 2 come riferimento
grid on;  xlabel('L_{mesh}');  ylabel('|u_y / u_y^{esatto} - 1|');
legend(sprintf('standard, \\nu = %.1f', nu_v(1)), sprintf('mean dil., \\nu = %.1f', nu_v(1)), ...
       sprintf('standard, \\nu = %.4f', nu_v(2)), sprintf('mean dil., \\nu = %.4f', nu_v(2)), ...
       'pendenza 2', 'Location', 'west');
title('Trave in flessione: convergenza della freccia');
