%% Patch test di Bonet con il Quad4 a deformazioni finite
clear; clc; close all;
addpath('function');

%% 1. Lettura dei dati
nome = 'Patch_NL';
cartella = ['Es_', nome];

elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);
nnod = size(nodes, 1);
bvol = zeros(nel, 2);                           % nessuna forza di volume

%% 2. Carichi, vincoli, punti di Gauss
f_gl = carichi(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);
X_gl = reshape(nodes(:, 2:3)', [], 1);
x_gl = X_gl;

%% 3. Newton-Raphson
dlam = 0.1;  
nincr = 10;  
tol = 1e-10;  
maxit = 30;

fprintf(' lam  iter   |R|/|F| alle iterazioni\n');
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

    fprintf('%4.1f %5d  ', lam, k-1);  fprintf(' %.0e', res);  fprintf('\n');

end

%% 4. Nodo interno e tensioni nei 16 punti di Gauss
x = reshape(x_gl, 2, [])';

fprintf('nodo 5: x = (%.6f, %.6f),  atteso (2X, 3Y/4) = (%.6f, %.6f)\n', ...
        x(5, 1), x(5, 2), 2*nodes(5, 2), 0.75*nodes(5, 3));

s = zeros(0, 3);

for i = 1:nel
    node_el = elements(i, 3:6);
    s = [s; tensioni_Quad4_NL(materials(elements(i, 2), 2:3), gp, nodes(node_el, 2:3), x(node_el, :))]; %#ok<AGROW>
end

J = 1.5;  mu = 100;  la = 100;                  % soluzione esatta

fprintf('sxx: da %.4f a %.4f   (esatto: %.4f)\n', min(s(:, 1)), max(s(:, 1)), mu/J*(4 - 1) + la/J*log(J));
fprintf('syy: da %.4f a %.4f   (esatto: %.4f)\n', min(s(:, 2)), max(s(:, 2)), mu/J*(9/16 - 1) + la/J*log(J));
fprintf('max |sxy| = %.1e\n', max(abs(s(:, 3))));

figure('Name', 'Patch test', 'Color', 'w');

plot_deformata_Q4(nodes, elements, x_gl - X_gl, 1);
