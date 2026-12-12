%% Patch test di Bonet in 3D con il Hex8 a deformazioni finite
clear; clc; close all;
addpath('function');

%% 1. Lettura dei dati
nome = 'Patch_H8_NL';
cartella = ['Es_', nome];

elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);
nnod = size(nodes, 1);
bvol = zeros(nel, 3);                           % nessuna forza di volume

%% 2. Carichi, vincoli, punti di Gauss
f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);
X_gl = reshape(nodes(:, 2:4)', [], 1);
x_gl = X_gl;

%% 3. Newton-Raphson
dlam = 0.1;
nincr = 10;
tol = 1e-10;
maxit = 30;
storia = cell(nincr, 1);

fprintf(' lam  iter   |R|/|F| alle iterazioni\n');
for n = 1:nincr

    lam = n*dlam;
    x_gl(gdl_v) = X_gl(gdl_v) + lam*u_v;

    res = [];

    for k = 1:maxit

        [t_gl, k_gl, fv_gl] = forze_tangente_H8(x_gl, nodes, elements, materials, kc, bvol, gp, gw);

        R = t_gl - lam*(f_gl + fv_gl);

        res(k) = norm(R(gdl_a))/norm([lam*(f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]);  %#ok<SAGROW>

        if res(k) < tol
            break;
        end

        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);
    end

    storia{n} = res;
    fprintf('%4.1f %5d  ', lam, k-1);  fprintf(' %.0e', res);  fprintf('\n');
end

%% 4. Nodi interni e tensioni nei 216 punti di Gauss
x = reshape(x_gl, 3, [])';
X = nodes(:, 2:4);
interni = setdiff(1:nnod, bc(:, 1));
fprintf('nodi interni: max |x - (2X, 3Y/4, 3Z/4)| = %.1e\n', max(max(abs(x(interni, :) - X(interni, :) .* [2 0.75 0.75]))));

s = zeros(0, 6);
Jg = zeros(0, 1);
for i = 1:nel
    node_el = elements(i, 3:10);
    [s_el, J_el] = tensioni_H8_NL(materials(elements(i, 2), 2:3), gp, X(node_el, :), x(node_el, :));
    s = [s; s_el];   %#ok<AGROW>
    Jg = [Jg; J_el]; %#ok<AGROW>
end

J = 2 * 0.75 * 0.75;  mu = 100;  la = 100;     % soluzione esatta
fprintf('J:   da %.6f a %.6f   (esatto %.6f)\n', min(Jg), max(Jg), J);
fprintf('s11: da %.4f a %.4f   (esatto %.4f)\n', min(s(:, 1)), max(s(:, 1)), mu/J*(4 - 1) + la/J*log(J));
fprintf('s22: da %.4f a %.4f   (esatto %.4f)\n', min(s(:, 2)), max(s(:, 2)), mu/J*(9/16 - 1) + la/J*log(J));
fprintf('s33: da %.4f a %.4f   (esatto %.4f)\n', min(s(:, 3)), max(s(:, 3)), mu/J*(9/16 - 1) + la/J*log(J));
fprintf('max |s12|, |s13|, |s23| = %.1e\n', max(max(abs(s(:, 4:6)))));

figure('Name', 'Patch test 3D', 'Color', 'w');
plot_deformata_H8(nodes, elements, x_gl - X_gl, 1);
title('Patch test 3D: x = (2X, 3Y/4, 3Z/4)');

plot_residuo(storia, tol);
