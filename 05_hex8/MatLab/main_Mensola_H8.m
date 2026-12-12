clear; clc; close all;
addpath('function');

%% Mensola 3D in Hex8 lineari: convergenza con la mesh e confronto con la trave
L = 10;  b = 1;  h = 1;
E = 1e4;  nu = 0.3;  P = 1;
[gp, gw] = Gauss(-1, 1, 2);

% trave: Eulero-Bernoulli + deformabilita' a taglio (Timoshenko, k = 5/6)
I = b * h^3/12;  G = E/(2 * (1 + nu));  A = b * h;
v_EB = P * L^3/(3 * E * I);
v_T = v_EB + P * L/(5/6 * G * A);
fprintf('trave: Eulero-Bernoulli v = %.5f,  con il taglio v = %.5f\n\n', v_EB, v_T);

mesh = [10 1 1
        20 2 2
        40 4 4
        80 4 4
        80 8 8];                           % nx (lunghezza), ny (larghezza), nz (altezza)

fprintf(' mesh (nx x ny x nz)   gdl     v punta   v/v_trave   sum R_z   tempo [s]\n');
for m = 1:size(mesh, 1)
    tic;
    nx = mesh(m, 1);  ny = mesh(m, 2);  nz = mesh(m, 3);
    [nodes, elements, bc, loads, kc, materials] = dati_Mensola_H8(L, b, h, nx, ny, nz, E, nu, P);
    nel = size(elements, 1);
    nnod = size(nodes, 1);
    bvol = zeros(nel, 3);

    f_gl = carichi_H8(loads, nnod);
    [gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
    [u, R, k_gl] = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw);

    punta = loads(:, 1);
    v = -mean(u(3 * punta));               % abbassamento (-u_z) medio della faccia di punta
    fprintf('  %3d x %d x %d        %6d   %.5f    %.4f    %.4f    %.1f\n', nx, ny, nz, 3 * nnod, v, v/v_T, sum(R(3:3:end)), toc);
end

%% Deformata della mesh 40 x 4 x 4
[nodes, elements, bc, loads, kc, materials] = dati_Mensola_H8(L, b, h, 40, 4, 4, E, nu, P);
nnod = size(nodes, 1);
f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
u = soluzione_lineare_H8(nodes, elements, materials, kc, zeros(size(elements, 1), 3), f_gl, gdl_a, gdl_v, u_v, gp, gw);

figure('Color', 'w');
plot_deformata_H8(nodes, elements, u, 5);
title('Mensola 40 x 4 x 4, deformata lineare (amp = 5)');
