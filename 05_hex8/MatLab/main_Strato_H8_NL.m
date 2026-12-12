%% Strato di Hex8 estruso dal Mio_20 contro il tuo Quad4 a deformazioni finite
clear; clc; close all;
addpath('function');

[gp, gw] = Gauss(-1, 1, 2);
dlam = 0.1;
nincr = 10;
tol = 1e-8;
maxit = 30;

%% 1. Quad4 a deformazioni finite (il tuo main_Mio_20_NL)
nome2 = 'Mio_20_NL';
cartella2 = ['Es_', nome2];
elements2 = load(fullfile(cartella2, ['elements_', nome2, '.txt']));
nodes2 = load(fullfile(cartella2, ['nodes_', nome2, '.txt']));
bc2 = load(fullfile(cartella2, ['bc_', nome2, '.txt']));
loads2 = load(fullfile(cartella2, ['loads_', nome2, '.txt']));
materials2 = load(fullfile(cartella2, ['materials_', nome2, '.txt']));
kc2 = load(fullfile(cartella2, ['kc_', nome2, '.txt']));

nnod2 = size(nodes2, 1);
bvol2 = zeros(size(elements2, 1), 2);
bvol2([5, 7], 1) = 20;
bvol2(6, 2) = -20;
f2 = carichi(loads2, nnod2);
[gdl_a2, gdl_v2, u_v2] = vincoli(bc2, nnod2);
X2 = reshape(nodes2(:, 2:3)', [], 1);
x2 = X2;

%% 2. Hex8 a deformazioni finite sullo strato estruso
nome = 'Strato_Mio_20_H8';
cartella = ['Es_', nome];
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

nel = size(elements, 1);
nnod = size(nodes, 1);
bvol = zeros(nel, 3);
bvol([5, 7], 1) = 20;
bvol(6, 2) = -20;
f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
X_gl = reshape(nodes(:, 2:4)', [], 1);
x_gl = X_gl;

%% 3. Newton-Raphson sui due modelli, stesso percorso di carico
storia = cell(nincr, 1);
fprintf(' lam   it Q4  it H8   ux16 Q4    ux16 H8    uy16 Q4    uy16 H8    max|u_H8 - u_Q4|\n');
for n = 1:nincr
    lam = n*dlam;

    % Quad4
    x2(gdl_v2) = X2(gdl_v2) + lam*u_v2;
    for k2 = 1:maxit
        [t2, kk2, fv2] = forze_tangente_Quad4(x2, nodes2, elements2, materials2, kc2, bvol2, gp, gw);
        R2 = t2 - lam*(f2 + fv2);
        if norm(R2(gdl_a2))/norm([lam*(f2(gdl_a2) + fv2(gdl_a2)); t2(gdl_v2)]) < tol
            break;
        end
        x2(gdl_a2) = x2(gdl_a2) - kk2(gdl_a2, gdl_a2)\R2(gdl_a2);
    end

    % Hex8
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

    u2 = reshape(x2 - X2, 2, [])';
    U = reshape(x_gl - X_gl, 3, [])';
    scarto = max([max(max(abs(U(1:nnod2, 1:2) - u2))), max(max(abs(U(nnod2 + 1:end, 1:2) - u2)))]);
    fprintf('%4.1f %5d %6d  %9.5f  %9.5f  %9.5f  %9.5f   %.1e\n', lam, k2-1, k-1, u2(16, 1), U(16, 1), u2(16, 2), U(16, 2), scarto);
end
fprintf('max |u_z| = %.1e\n', max(abs(U(:, 3))));

%% 4. J negli elementi alla fine, residuo
x = reshape(x_gl, 3, [])';
J_el = zeros(nel, 1);
for i = 1:nel
    node_el = elements(i, 3:10);
    [~, J_gp] = tensioni_H8_NL(materials(elements(i, 2), 2:3), gp, nodes(node_el, 2:4), x(node_el, :));
    J_el(i) = mean(J_gp);
end

figure('Name', 'Strato Mio_20 non lineare', 'Color', 'w');
plot_campo_H8(nodes, elements, x_gl - X_gl, 1, J_el, 'J');
view(0, 70);
title('Strato Mio\_20, deformata non lineare (amp = 1) e J');

plot_residuo(storia, tol);
