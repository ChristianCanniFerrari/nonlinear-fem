%% Confronto lineare / non lineare sull'esercizio Mio 13 (rettangolo con carico a farfalla)
% Per carichi piccoli le due soluzioni devono coincidere, per carichi grandi si separano.
% Si cerca lo spostamento oltre il quale l'ipotesi di piccoli spostamenti non e' piu' affidabile.
clear; clc; close all;
addpath('function');

%% 1. Dati (come main_Rettangolo_NL)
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
f_gl = carichi(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);
X_gl = reshape(nodes(:, 2:3)', [], 1);
nodo_c = 1070;                                  % nodo di controllo (lato destro, in alto)
L_rif = 5;                                      % lunghezza del rettangolo

%% 2. Soluzione lineare con il carico di riferimento (lam = 1), come nel main lineare
k_gl = zeros(2 * nnod);
f_lin = f_gl;
for i = 1:nel
    node_el = elements(i, 3:6);
    [k_el, f_el] = k_el_Q_4(materials(elements(i, 2), 2:3), bvol(i, 1), bvol(i, 2), gp, gw, nodes(node_el, 2:3));
    [k_gl, ~, f_lin] = assemblaggio_Q4_NL(k_gl, zeros(2 * nnod, 1), f_lin, k_el, zeros(8, 1), f_el, node_el);
end
for i = 1:size(kc, 1)
    g = 2 * kc(i, 1) - 1 : 2 * kc(i, 1);
    k_gl(g, g) = k_gl(g, g) + diag(kc(i, 2:3)');
end
u_lin = zeros(2 * nnod, 1);
u_lin(gdl_v) = u_v;
u_lin(gdl_a) = k_gl(gdl_a, gdl_a)\(f_lin(gdl_a) - k_gl(gdl_a, gdl_v) * u_v);

%% 3. Percorso non lineare: per ogni lam si riparte dalla configurazione del lam precedente
lam_v = [logspace(-3, 0, 7), 2, 3, 5, 7, 10, 15, 20, 25, 30, 40, 50, 60];    % Aumenta in maniera logaritmica il lambda

dlam_max = 1;                                   % passo massimo tra due configurazioni di equilibrio
tol = 1e-10;                                    % Tolleranza di Newton
x_gl = X_gl;                                    % Partenza attuale = posizione iniziale

lam_prec = 0;
tab = zeros(numel(lam_v), 7);

u_def = zeros(2 * nnod, numel(lam_v));          % spostamenti salvati per le deformate

for j = 1:numel(lam_v)
    lam = lam_v(j);
    nsub = ceil((lam - lam_prec)/dlam_max - 1e-9);

    % Ci sono alcuni passi che sono troppo grandi es: 40 -> 50
    % con un incremento cosi grande il Newton potrebbe divergere
    % Si creano un serie di sottopassi lambda_max = 1, per passare da 40 ->
    % 41 -> 42 ... -> 50

    for s = 1:nsub
        lam_s = lam_prec + s*(lam - lam_prec)/nsub;
        % Il lambda_s di incremento incrementa solo di 1 in volta
        x_gl(gdl_v) = X_gl(gdl_v) + lam_s*u_v;

        for k = 1:30
            [t_gl, k_g, fv_gl] = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw);
            R = t_gl - lam_s*(f_gl + fv_gl);

            if norm(R(gdl_a))/norm([lam_s*(f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]) < tol
                break;
            end

            x_gl(gdl_a) = x_gl(gdl_a) - k_g(gdl_a, gdl_a)\R(gdl_a);
        end
    end

    lam_prec = lam;
    u = x_gl - X_gl;

    u_l = lam*u_lin;                       % La u_lin per lambda maggiori si calcola come prodotto di lambda per la soluzione precedente
    err = max(abs(u - u_l))/max(abs(u));                       % errore del lineare rispetto al non lineare

    % Si calcola il modulo dello spostamento di ogni nodo, si prende il massimo e lo si divide per la lunghezza
    d = max(sqrt(u(1:2:end).^2 + u(2:2:end).^2))/L_rif;       % spostamento massimo / L

    tab(j, :) = [lam, d, rotazione_max(u, nodes, elements), u(2*nodo_c - 1), u(2*nodo_c), u_l(2*nodo_c), err];
    u_def(:, j) = u;
end

%% 4. Tabella e soglie
fprintf('      lam   |u|max/L  rot [gradi]      ux1070 NL   uy1070 NL   uy1070 lin   errore lin\n');
fprintf('%9.3g  %9.5f  %10.2f  %13.5f  %10.5f  %11.5f  %11.2e\n', tab');
fprintf('\nerrore/lam per lam piccoli (deve essere costante): %s\n', sprintf('%.3f ', tab(1:5, 7)./tab(1:5, 1)));

for e_s = [0.01, 0.05, 0.10]
    d_s = exp(interp1(log(tab(:, 7)), log(tab(:, 2)), log(e_s)));
    th_s = interp1(log(tab(:, 7)), tab(:, 3), log(e_s));
    fprintf('errore %3.0f%%  ->  |u|max/L = %.3f   (rotazione massima circa %.1f gradi)\n', 100*e_s, d_s, th_s);
end

%% 5. Figure: errore, curva carico-spostamento, deformate
figure('Color', 'w');
loglog(tab(:, 2), tab(:, 7), 'o-', 'LineWidth', 1.5); hold on;
loglog(tab(1:4, 2), tab(1, 7)*tab(1:4, 2)/tab(1, 2), 'k:');
yline(0.01, 'g--', '1%');  yline(0.05, '--', '5%', 'Color', [1 0.5 0]);  yline(0.10, 'r--', '10%');
grid on;  xlabel('|u|_{max} / L');  ylabel('max|u_{NL} - u_{lin}| / max|u_{NL}|');
legend('errore del lineare', 'pendenza 1', 'Location', 'northwest');

figure('Color', 'w');
plot(-tab(:, 5), tab(:, 1), 'o-', -tab(:, 6), tab(:, 1), '--', 'LineWidth', 1.5);
grid on;  xlabel('-u_y nodo 1070');  ylabel('\lambda');  legend('non lineare', 'lineare', 'Location', 'best');

j = find(lam_v == 60);
figure('Color', 'w');
subplot(1, 2, 1);  plot_deformata_Q4(nodes, elements, lam_v(j)*u_lin, 1);  title('lineare, \lambda = 60');
subplot(1, 2, 2);  plot_deformata_Q4(nodes, elements, u_def(:, j), 1);     title('non lineare, \lambda = 60');


function th = rotazione_max(u, nodes, elements)
% massima rotazione rigida degli elementi (al centro): F = R U, in 2D theta = atan2(F21 - F12, F11 + F22)
dN_dxi = 0.25 * [-1   1   1  -1
                 -1  -1   1   1];
x = nodes(:, 2:3) + [u(1:2:end), u(2:2:end)];
th = 0;
for i = 1:size(elements, 1)
    node_el = elements(i, 3:6);
    F = x(node_el, :)' * ((dN_dxi * nodes(node_el, 2:3))\dN_dxi)';
    th = max(th, abs(atan2(F(2, 1) - F(1, 2), F(1, 1) + F(2, 2))));
end
th = th*180/pi;
end