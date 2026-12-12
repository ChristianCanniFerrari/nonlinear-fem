%% Mensola 3D in Hex8 a deformazioni finite: grandi spostamenti contro l'elastica
clear; clc; close all;
addpath('function');

%% 1. Dati: mensola L x b x h, incastro in X = 0, carico P = lam*EI/L^2 verso -Z sulla faccia di punta
L = 10;  b = 1;  h = 1;
E = 1e4;  nu = 0.3;
nx = 40;  ny = 1;  nz = 4;
EI = E * b * h^3/12;
P_rif = EI/L^2;                                 % lam = P*L^2/EI

[nodes, elements, bc, loads, kc, materials] = dati_Mensola_H8(L, b, h, nx, ny, nz, E, nu, P_rif);
nel = size(elements, 1);
nnod = size(nodes, 1);
bvol = zeros(nel, 3);

%% 2. Carichi, vincoli, punti di Gauss
f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
[gp, gw] = Gauss(-1, 1, 2);
X_gl = reshape(nodes(:, 2:4)', [], 1);
x_gl = X_gl;
punta = loads(:, 1);                            % nodi della faccia di punta

%% 3. Newton-Raphson
dlam = 0.5;
nincr = 20;
tol = 1e-8;
maxit = 30;
out = zeros(nincr + 1, 3);                      % lam, v/L, u/L
storia = cell(nincr, 1);

tic;
fprintf('mesh %d x %d x %d, %d gdl\n', nx, ny, nz, 3 * nnod);
fprintf(' PL^2/EI  iter    v/L      u/L    |R|/|F| alle iterazioni\n');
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

    u = x_gl - X_gl;
    v = -mean(u(3 * punta));                    % abbassamento della punta (-u_z)
    w = -mean(u(3 * punta - 2));                % rientro della punta verso l'incastro (-u_x)
    out(n + 1, :) = [lam, v/L, w/L];

    if mod(n, 2) == 0 || n == 1
        fprintf(' %6.1f %5d %9.4f %8.4f  ', lam, k-1, v/L, w/L);
        fprintf(' %.0e', res);  fprintf('\n');
    end
    if res(k) >= tol
        fprintf(' Nessuna convergenza a PL^2/EI = %.1f\n', lam);  break
    end
end
fprintf('tempo %.0f s\n', toc);

%% 4. Confronto con l'elastica (esercizio 12)
rif = [1 0.3017 0.0564;  2 0.4935 0.1606;  5 0.7138 0.3876;  10 0.8106 0.5550];
fprintf('\n lam   v/L Hex8  v/L elastica   u/L Hex8  u/L elastica\n');
for j = 1:4
    [~, i] = min(abs(out(:, 1) - rif(j, 1)));
    fprintf('%4d  %9.4f  %11.4f  %9.4f  %11.4f\n', rif(j, 1), out(i, 2), rif(j, 2), out(i, 3), rif(j, 3));
end

%% 5. Tensione di von Mises e J per elemento (media sui punti di Gauss)
x = reshape(x_gl, 3, [])';
s_vm = zeros(nel, 1);
J_el = zeros(nel, 1);
for i = 1:nel
    node_el = elements(i, 3:10);
    [s, J_gp] = tensioni_H8_NL(materials(elements(i, 2), 2:3), gp, nodes(node_el, 2:4), x(node_el, :));
    p = mean(s(:, 1:3), 2);                                         % pressione p = tr(sigma)/3
    dev = s(:, 1:3) - p;                                            % parte deviatorica (diagonale)
    vm = sqrt(1.5 * (sum(dev.^2, 2) + 2 * sum(s(:, 4:6).^2, 2)));   % sqrt(3/2 s:s)
    s_vm(i) = mean(vm);
    J_el(i) = mean(J_gp);
end
fprintf('\nJ: min %.3f  max %.3f      von Mises max %.1f\n', min(J_el), max(J_el), max(s_vm));

%% 6. Figure
figure('Name', 'Curva carico-spostamento', 'Color', 'w');
plot(out(:, 2), out(:, 1), '-', out(:, 3), out(:, 1), '--', 'LineWidth', 1.5);  hold on;
plot(rif(:, 2), rif(:, 1), 'ko', rif(:, 3), rif(:, 1), 'ks');  grid on;
xlabel('spostamento della punta / L');  ylabel('PL^2/EI');
legend('v Hex8', 'u Hex8', 'v elastica', 'u elastica', 'Location', 'southeast');

figure('Name', 'von Mises', 'Color', 'w');
plot_campo_H8(nodes, elements, x_gl - X_gl, 1, s_vm, 'von Mises');
view(0, 10);
title('PL^2/EI = 10, tensione di von Mises');

figure('Name', 'J', 'Color', 'w');
plot_campo_H8(nodes, elements, x_gl - X_gl, 1, J_el, 'J');
view(0, 10);
title('PL^2/EI = 10, J = det F');

plot_residuo(storia, tol);
