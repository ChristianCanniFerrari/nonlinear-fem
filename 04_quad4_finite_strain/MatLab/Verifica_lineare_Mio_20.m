%% Confronto con il codice lineare (k_el_Q_4) sull'esercizio Mio_20:
% 1) a carico piccolo il NL deve dare la soluzione lineare;  2) a carico pieno no.

clear; clc; close all;
addpath('function');

nome = 'Mio_20_NL';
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
bvol([5, 7], 1) = 20;  
bvol(6, 2) = -20;

f_gl = carichi(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli(bc, nnod);

[gp, gw] = Gauss(-1, 1, 2);

X_gl = reshape(nodes(:, 2:3)', [], 1);

%% 1. Soluzione lineare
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

%% 2. Non lineare a carico piccolo (un solo incremento): deve tendere al lineare
fprintf('    lam     max|u_NL/lam - u_lin| / max|u_lin|\n');

for lam_fin = [1e-2, 1e-3, 1e-4, 1e-5]
    u_NL = soluzione_NL(lam_fin, 1, 1e-10, X_gl, gdl_a, gdl_v, u_v, f_gl, nodes, elements, materials, kc, bvol, gp, gw);
    fprintf('  %6.0e   %10.2e\n', lam_fin, max(abs(u_NL/lam_fin - u_lin))/max(abs(u_lin)));
end

%% 3. Carico pieno: lineare e non lineare a confronto
u_NL = soluzione_NL(1, 10, 1e-8, X_gl, gdl_a, gdl_v, u_v, f_gl, nodes, elements, materials, kc, bvol, gp, gw);
fprintf('\nnodo 16 a carico pieno:  lineare (%.4f, %.4f)   non lineare (%.4f, %.4f)\n', ...
        u_lin(31), u_lin(32), u_NL(31), u_NL(32));
figure('Color', 'w');
subplot(1, 2, 1);  plot_deformata_Q4(nodes, elements, u_lin, 1);  title('lineare (amp = 1)');
subplot(1, 2, 2);  plot_deformata_Q4(nodes, elements, u_NL, 1);   title('non lineare');



function u = soluzione_NL(lam_fin, nincr, tol, X_gl, gdl_a, gdl_v, u_v, f_gl, nodes, elements, materials, kc, bvol, gp, gw)

x_gl = X_gl;

for n = 1:nincr

    lam = lam_fin*n/nincr;
    x_gl(gdl_v) = X_gl(gdl_v) + lam*u_v;

    for k = 1:30

        [t_gl, k_gl, fv_gl] = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw);
        R = t_gl - lam*(f_gl + fv_gl);

        if norm(R(gdl_a))/norm([lam*(f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]) < tol
            break; 
        end

        x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);
    end
end

u = x_gl - X_gl;
end
