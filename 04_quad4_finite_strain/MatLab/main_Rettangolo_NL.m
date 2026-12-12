%% Esercizio rettangolo Quad-4 in flessione Non Lineare
clear; clc; close all;
addpath('function');

%% 1. Lettore dei dati
nome = 'Quad4_Rettangolo_NL';
cartella = ['Es_', nome];

elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);
nnod = size(nodes, 1);

bvol = zeros(nel, 2);
bvol([4, 5], 1) = 1e3;          
bvol(6:10, 2) = 100;            

%% 2. Carichi nodali, vincoli, punti di Gauss
f_gl = carichi(loads, nnod);                 % Restituisce la forza globale del sistema
[gdl_a, gdl_v, u_v] = vincoli(bc, nnod);     % Restituisce gdl_a, gdl_v, u_v
[gp, gw] = Gauss(-1, 1, 2);                  % Calcola i punti e pesi di Gauss

X_gl = reshape(nodes(:, 2:3)', [], 1);       % Configurazione iniziale
x_gl = X_gl;                                 % Configurazione attuale

%% 3. Newton-Raphson
dlam = 0.1;                                  % Incremento del carico
nincr = 10;                                  % Incrementi totali svolti
tol = 1e-8;                                  % Tolleranza per Newton
maxit = 30;                                  % Numero massimo di iterazioni
nodo_c = 1070;                               % Nodo da controllare

out = zeros(nincr + 1, 3);                   % Vettore dove si posizionano le uscite


fprintf('  lam   iter     ux1070     uy1070    |R|/|F|  alle iterazioni\n');

storia = cell(nincr, 1);                     % Salvo il residuo ad ogni iterazione per il plot

for n = 1:nincr
    lam = n*dlam;                            % Si incrementa il carico aumentando lambda
    x_gl(gdl_v) = X_gl(gdl_v) + lam*u_v;     % Si aggiungono spostamenti vincolati se presenti

    res = [];                                % Si salvano qui i residui

    for k = 1:maxit
        [t_gl, k_gl, fv_gl] = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw);

        R = t_gl - lam * (f_gl + fv_gl);                                                   % Si calcola il residuo
        res(k) = norm(R(gdl_a))/norm([lam * (f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]);   %#ok<SAGROW>  % Si salva il residuo e si calcola

        storia{n} = res;                     % Salva i residui per i plot
        if res(k) < tol                      % Controllo del residuo
            break;
        end

        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);      % Passo di Newton
    end

    u = x_gl - X_gl;               % Spostamento risultante

    out(n + 1, :) = [lam, u(2 * nodo_c - 1), u(2 * nodo_c)];           % Si salvano i risultati

    fprintf('%4.1f   %5d    %10.5f   %10.5f  ', lam, k - 1, u(2 * nodo_c - 1), u(2 * nodo_c));    % Stampa a terminale
    fprintf(' %.0e', res);
    fprintf('\n');

    if res(k) >= tol                                           % Controllo di mancata convergenza
        fprintf(' Nessuna convergenza a lam = %.2f\n', lam);
        break
    end
end


%% 4. Spostamenti e reazioni vincolari
ux = u(1:2:end);
uy = u(2:2:end);

fprintf('----------------------------------------------------------------\n');
fprintf('  \t\t  ux  \t\t  uy  \n');
fprintf('----------------------------------------------------------------\n');

for i = 1:nnod
    fprintf('  %d   %15.6e  %15.6e  \n', i, ux(i), uy(i));
end


Rx = R(1:2:end);
Ry = R(2:2:end);

nodi_vinc = bc(:, 1)';

fprintf('----------------------------------------------------------------\n');
fprintf('  \t\t  Rx  \t\t  Ry  \n');
fprintf('----------------------------------------------------------------\n');

for i = nodi_vinc
    fprintf('  %d   %15.6e  %15.6e  \n', i, Rx(i), Ry(i));
end

%% 5. Plot curva carico-spostamento e deformata
figure('Name', 'Curva carico-spostamento', 'Color', 'w');
plot(out(:, 3), out(:, 1), 'o-', 'Color', 'r', 'LineWidth', 2.5); hold on; grid on;
plot(out(:, 2), out(:, 1), 's--', 'Color', 'g', 'LineWidth', 2.5);
xlabel('spostamento');
ylabel('\lambda');
legend('u_y nodo 1070', 'u_x nodo 1070', 'Location', 'best');

figure('Name', 'Deformata', 'Color', 'w');
plot_deformata_Q4(nodes, elements, u, 1);

plot_J_Q4(nodes, elements, u);             % Controllo dello jacobiano
plot_residuo(storia, tol);                 % Stampa il residuo