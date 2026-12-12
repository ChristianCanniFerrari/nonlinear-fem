%% Barra in flessione H8 - Studio del Volumetric locking e Analisi della convergenza
%% Intestazione
clear; clc; close all;                        % Pulizia Variabili
addpath('function');                          % Aggiunta funzioni per l'elemento

%% Caricamento file
nome = 'Flessione_Hex8';                      % Nome della cartella
cartella = ['Es_', nome];                     % Prende cartella

elements  = load(fullfile(cartella, ['elements_', nome, '.txt']));     % Carica elements
nodes     = load(fullfile(cartella, ['nodes_', nome, '.txt']));        % Carica nodes
bc        = load(fullfile(cartella, ['bc_', nome, '.txt']));           % Carica bc
loads     = load(fullfile(cartella, ['loads_', nome, '.txt']));        % Carica loads
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));    % Carica materials
kc        = load(fullfile(cartella, ['kc_', nome, '.txt']));           % Carica kc

%% Parametri del problema
X_min = min(nodes(:, 2));   % Primo nodo sulla trave in x
X_max = max(nodes(:, 2));   % Ultimo nodo sulla trave in x
L_tot  = X_max - X_min;     % Lunghezza della trave [mm]

Y_min = min(nodes(:, 3));   % Primo nodo sulla trave in y
Y_max = max(nodes(:, 3));   % Ultimo nodo sulla trave in y
H = Y_max - Y_min;          % Altezza della trave

c = H/2;                    % Asse neutro

q     = 10;                 % Carico [N/mm^2]

nel  = size(elements, 1);      % Numero di elementi
nnod = size(nodes, 1);         % Numero di nodi

bvol = zeros(nel, 3);          % Carichi di volume

%% Chiamata alle funzioni
a = -1;       % Estremo sinistro intervallo 
b = 1;        % Estremo destro intervallo
n_g = 2;      % è il numero di punti di Gauss per direzione
[gp, gw] = Gauss(a, b, n_g);        % Restituisce i punti di Gauss

f_gl = carichi_H8(loads, nnod);               % Inserisce in f_gl le forze esterne
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);   % Restituisce gdl_a, gdl_v, u_v

X_gl = reshape(nodes(:, 2:4)', [], 1);        % X_gl = [x1, y1, z1, ....]

nodi_dx = find(abs(nodes(:, 2) - X_max) < 1e-6);   % Salva i nodi sul bordo dx

E = materials(1, 2);                % Modulo di Young


%% Ciclo su vari coefficienti di Poisson
nu_v = [0.3, 0.45, 0.49, 0.499, 0.4999, 0.49999];     % Coefficienti di Poisson

tab = zeros(numel(nu_v), 4);     % Tab dove si salvano i risultati
fprintf('\n  LINEARE: nodi_dx / soluzione esatta \n    nu    soluzione esatta    standard     mean dil. \n');

% Ciclo su nu_v
for j = 1:numel(nu_v)
    nu = nu_v(j);            % Ad ogni ciclo assume un nuovo valore di nu
    materials(:, 3) = nu;    % Lo si posiziona in materials

    uy = zeros(1, 2);        % Contiene la freccia media per i due elementi: u
                             % y(1) per lo standard, uy(2) per il mean dilatation.
    
    for md = [0 1]
        % Caclolo della matrice di rigdezza lineare
        [~, k0] = forze_tangente_H8_MD(X_gl, nodes, elements, materials, kc, bvol, gp, gw, md);  

        u = zeros(3 * nnod, 1);                     % Vettore degli spostamenti globali
        u(gdl_a) = k0(gdl_a, gdl_a)\f_gl(gdl_a);    % Soluzione del sistema lineare
        U = reshape(u, 3, [])';                     % Sistema la soluzione

        uy(md + 1) = mean(U(nodi_dx, 2));      % Inserisce in uy la freccia media sul bordo destro
    end
    
    Ep    = E/(1 - nu^2);      % Modulo in deformazione Piana
    nup   = nu/(1 - nu);      % Poisson in deformazione Piana
    uy_es = -q/(2*c*Ep) * (L_tot^2 + nup*(nodes(nodi_dx, 3) - c).^2) + q*nup*c/(2*Ep);   % Soluzione Lineare Esatta

    % Stampa della tabella con i risultati
    % nu -->  media della soluzione esatta
    % --> uy(1) (Standard) / uy_esatta
    % --> uy(2) (Mean dil.)/ uy_esatta
    tab(j, :) = [nu, mean(uy_es), uy(1)/mean(uy_es), uy(2)/mean(uy_es)];
    fprintf(' %8.5f  %10.4e  %9.4f  %9.4f\n', tab(j, :));
end


%% Parte Non-Lineare: nu = 0.4999
%% Dati
nu = 0.4999;             % Poisson materiale incomprimibile
materials(:, 3) = nu;    % Salviamolo in materials

%% Settaggio del cicloo
nincr = 10;                  % Numero di incrementi di carico totali
tol   = 1e-8;                % Tolleranza
maxit = 30;                  % Numero massimo di iterazioni consentite

lam_max = 10;                          % Moltiplicatore di carico per vedere la Non_linearità
lam_v   = (1:nincr)/nincr * lam_max;   % Storia di incrementi

uy_nl = zeros(nincr + 1, 2);     % freccia media del bordo dx: colonna 1 standard, 2 mean dilatation
ux_nl = zeros(nincr + 1, 2);     % spostamento orizzontale medio del bordo dx

x_fin = zeros(3 * nnod, 2);  % Conterrà le posizioni finali
p_fin = zeros(nel, 2);       % Conterra le pressioni finali

storia_md = cell(nincr, 1);  % Salva i residui del mean dilatation per il plot del residuo

%% Ciclo di Newton per md = 0 | md = 1
% Ciclo su standard e mean dilatation
nomi = {'STANDARD', 'MEAN DILATATION'};    % Per la tabella del residuo
for md = [0 1]
    x_gl = X_gl;     % Posizione attuale uguale a quella iniziale all'inizio
    
    fprintf('\n %s (nu = %.4f)\n   lam      q    iter    uy medio    |R|/|F| alle iterazioni\n', nomi{md + 1}, nu);
    % Ciclo su numero di incrementi
    for n = 1:nincr
        lam = lam_v(n);    % Cambia per ogni nuovo incremento
        res = [];          % Si salvano i residui per il controllo di convergenza
        
        % Ciclo di Newton-Rhpason
        for k = 1:maxit
            % Calcola tutte le grandezze in uscita
            [t_gl, k_gl, fv_gl, p_el] = forze_tangente_H8_MD(x_gl, nodes, elements, materials, kc, bvol, gp, gw, md);
            R = t_gl - lam * (f_gl + fv_gl);   % Residuo
            % Reisiduo normalizzato
            res(k) = norm(R(gdl_a))/norm([lam * (f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]);   %#ok<SAGROW>
            
            % Controllo del rispetto della tolleranza
            if res(k) < tol
                break
            end

            x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);   % Passo di Newton (Correzione)
        end

        % Controllo di mancata convergenza
        if res(end) >= tol
            fprintf(' Newton non converge: md = %d, incremento %d\n', md, n);
        end
            
        if md == 1
            storia_md{n} = res;   % Salva il residuo per il plot
        end

        U = reshape(x_gl - X_gl, 3, [])';             % Riordina il vettore finale
        uy_nl(n + 1, md + 1) = mean(U(nodi_dx, 2));   % Inserisce uy le media dello spostamento in y
        ux_nl(n + 1, md + 1) = mean(U(nodi_dx, 1));   % Media degli spostamenti dei nodi in x

        % Tabella dei Residui per ogni iterzazione
        fprintf(' %5.1f  %6.1f  %4d  %10.4f  ', lam, lam * q, numel(res) - 1, uy_nl(n + 1, md + 1));
        fprintf(' %.0e', res);
        fprintf('\n');
    end

    x_fin(:, md + 1) = x_gl;         % Salviamo in x le x attuali
    p_fin(:, md + 1) = p_el;         % Salviamo le pressioni sull'elemento
end

j5 = find(nu_v == 0.4999);         % Cerca nella tabella del plot lineare la colonna di nu = 0.4999
uy_lin = tab(j5, 4) * tab(j5, 2);  % Freccia lineare mean dilatation, lam = 1

fprintf('\n NON LINEARE (nu = %.4f): bordo dx\n  lambda   uy std    uy md     uy lin    ux md\n', nu);
fprintf(' %6.2f  %8.4f  %8.4f  %8.4f  %8.4f\n', ...
        [0, lam_v; uy_nl(:, 1)'; uy_nl(:, 2)'; [0, lam_v]*uy_lin; ux_nl(:, 2)']);


%% Plot
figure('Name', 'Curva di carico', 'Color', 'w');            % Figura 1
qq = q * [0, lam_v];                                        % Carico applicato
plot(-uy_nl(:, 1), qq, 'o-', 'LineWidth', 2.5); hold on;    % Standard non lineare
plot(-uy_nl(:, 2), qq, 's-', 'LineWidth', 2.5);             % Mean-dil. non lineare
plot(-[0, lam_v]*uy_lin, qq, 'k--', 'LineWidth', 2);        % mean-dil lin
grid on;  xlabel('-u_y bordo dx');  ylabel('q');
legend('standard', 'mean dilatation', 'lineare (mean dil.)', 'Location', 'southeast');

figure('Name', 'Accorciamento', 'Color', 'w');              % Figura 2
plot(-ux_nl(:, 1), qq, 'o-', 'LineWidth', 2.5); hold on;    % Standard non lineare
plot(-ux_nl(:, 2), qq, 's-', 'LineWidth', 2.5);             % Mean-dil. non lineare
grid on;  xlabel('-u_x bordo dx');  ylabel('q');
legend('standard', 'mean dilatation', 'Location', 'southeast');

figure('Name', 'Locking volumetrico', 'Color', 'w');                   % Figure 3
semilogx(0.5 - tab(:, 1), tab(:, 3), 'o-', 'LineWidth', 2.5); hold on;   % Plot logaritmico
semilogx(0.5 - tab(:, 1), tab(:, 4), 'o-', 'LineWidth', 2.5); hold on;   % Plot logaritmico
yline(1, 'k--', 'LineWidth',  2);                                        % Soluzione esatta
set(gca, 'XDir', 'reverse');  grid on;
xlabel('0.5 - \nu');  ylabel('soluzione numerica/soluzione esatta');
legend('Hex8 standard', 'Hex8 mean dilatation', 'soluzione esatta', 'Location', 'southwest');
title('Trave Lineare');

figure('Name', 'Pressione', 'Color', 'w');    % Figure 4
titoli = {'standard', 'mean dilatation'};     % Pressione distribuita sulla trave
for md = [0 1]
    subplot(1, 2, md + 1);
    plot_campo_H8(nodes, elements, x_fin(:, md + 1) - X_gl, 1, p_fin(:, md + 1), 'p');
    view(0, 90);
    title([titoli{md + 1}, ': deformata (amp = 1) e pressione']);
end

plot_residuo(storia_md, tol);       % Plot del Residuo
