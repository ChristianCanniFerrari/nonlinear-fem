clear; clc; close all;
addpath('function');

%% 1. Lettura dei dati
nome = 'Mensola_NL';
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

%% 2. Carichi, vincoli, punti di Gauss
f_gl = carichi(loads, nnod);             % P = lam*EI/L^2,  lam = P*L^2/EI
[gdl_a, gdl_v, u_v] = vincoli(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);
X_gl = reshape(nodes(:, 2:3)', [], 1);
x_gl = X_gl;
Lt = max(nodes(:, 2)) - min(nodes(:, 2));       % luce della mensola
punta = loads(:, 1);                            % nodi della sezione di punta

%% 3. Newton-Raphson
dlam = 0.2;  
nincr = 50;  
tol = 1e-7;  
maxit = 30;

out = zeros(nincr + 1, 3);                      % lam, v/L, u/L

fprintf(' P*L^2/EI  iter     v/L      u/L   |R|/|F| alle iterazioni\n');

for n = 1:nincr

    lam = n*dlam;
    x_gl(gdl_v) = X_gl(gdl_v) + lam*u_v;

    res = [];
    
    for k = 1:maxit
        [t_gl, k_gl, fv_gl] = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw);

        R = t_gl - lam*(f_gl + fv_gl);

        res(k) = norm(R(gdl_a))/norm([lam*(f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]);  %#ok<SAGROW>

        if res(k) < tol
            break; 
        end

        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);
    end

    u = x_gl - X_gl;
    v = -mean(u(2*punta));                      % abbassamento della punta
    w = -mean(u(2*punta - 1));                  % spostamento verso l'incastro

    out(n + 1, :) = [lam, v/Lt, w/Lt];

    if mod(n, 5) == 0 || n == 1
        fprintf(' %7.1f %5d %9.4f %8.4f  ', lam, k-1, v/Lt, w/Lt);
        fprintf(' %.0e', res);  fprintf('\n');
    end

    if res(k) >= tol
        fprintf(' Nessuna convergenza a PL^2/EI = %.1f\n', lam);  break
    end
end

%% 4. Confronto con l'elastica e con il traliccio (esercizio 12)

rif = [1 0.3017 0.0564 0.3025;  2 0.4935 0.1606 0.4949;
       5 0.7138 0.3876 0.7165; 10 0.8106 0.5550 0.8146];

fprintf('\n lam   v/L Quad4  v/L elastica  v/L traliccio   u/L Quad4  u/L elastica\n');

for j = 1:4
    [~, i] = min(abs(out(:, 1) - rif(j, 1)));
    fprintf('%4d  %9.4f  %11.4f  %13.4f  %10.4f  %11.4f\n', rif(j, 1), out(i, 2), rif(j, 2), rif(j, 4), out(i, 3), rif(j, 3));
end

figure('Name', 'Curva carico-spostamento', 'Color', 'w');
plot(out(:, 2), out(:, 1), '-', out(:, 3), out(:, 1), '--', 'LineWidth', 1.5);  hold on;
plot(rif(:, 2), rif(:, 1), 'ko', rif(:, 3), rif(:, 1), 'ks');  grid on;
xlabel('spostamento della punta / L');  ylabel('PL^2/EI');
legend('v Quad4', 'u Quad4', 'v elastica', 'u elastica', 'Location', 'southeast');

figure('Name', 'Deformata', 'Color', 'w');
plot_deformata_Q4(nodes, elements, x_gl - X_gl, 1);
