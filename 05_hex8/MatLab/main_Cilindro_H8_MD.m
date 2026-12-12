%% Cilindro spesso (Mio_8) come strato di Hex8: locking volumetrico e mean dilatation
clear; clc; close all;
addpath('function');

%% 1. Dati
nome = 'Cilindro_H8';
cartella = ['Es_', nome];
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
materials = load(fullfile(cartella, ['materials_', nome, '.txt']));
kc = load(fullfile(cartella, ['kc_', nome, '.txt']));

R_in = 5;  R_out = 10;  q = 0.8;                   % come nel Gen_File
nel = size(elements, 1);
nnod = size(nodes, 1);
bvol = zeros(nel, 3);
[gp, gw] = Gauss(-1, 1, 2);
f_gl = carichi_H8(loads, nnod);
[gdl_a, gdl_v, u_v] = vincoli_H8(bc, nnod);
X_gl = reshape(nodes(:, 2:4)', [], 1);
E = materials(1, 2);

nodi_in = find(abs(sqrt(nodes(:, 2).^2 + nodes(:, 3).^2) - R_in) < 1e-6);   % nodi sul raggio interno
e_r = nodes(nodi_in, 2:3)/R_in;                                              % versori radiali

%% 2. Parte lineare: x = X, una sola soluzione K u = f, al variare di nu
nu_v = [0.3 0.45 0.49 0.499 0.4999 0.49999];
tab = zeros(numel(nu_v), 4);
fprintf('\n LINEARE: u_r interno / Lame\n     nu      u_r Lame    standard   mean dil.\n');
for j = 1:numel(nu_v)
    nu = nu_v(j);
    materials(:, 3) = nu;
    ur = zeros(1, 2);
    for md = [0 1]
        [~, k0] = forze_tangente_H8_MD(X_gl, nodes, elements, materials, kc, bvol, gp, gw, md);
        u = zeros(3 * nnod, 1);
        u(gdl_a) = k0(gdl_a, gdl_a)\f_gl(gdl_a);
        U = reshape(u, 3, [])';
        ur(md + 1) = mean(sum(U(nodi_in, 1:2) .* e_r, 2));           % media di u . e_r
    end
    A_ = q * R_in^2/(R_out^2 - R_in^2);                              % Lame in deformazione piana
    B_ = q * R_in^2 * R_out^2/(R_out^2 - R_in^2);
    ur_lame = (1 + nu)/E * ((1 - 2 * nu) * A_ * R_in + B_/R_in);
    tab(j, :) = [nu, ur_lame, ur(1)/ur_lame, ur(2)/ur_lame];
    fprintf(' %8.5f  %10.4e  %9.4f  %9.4f\n', tab(j, :));
end

%% 3. Parte non lineare: nu = 0.4999, carico q in nincr incrementi
nu = 0.4999;
materials(:, 3) = nu;
mu = E/(2 * (1 + nu));
nincr = 10;  tol = 1e-8;  maxit = 30;
lam_v = (1:nincr)/nincr;
a = zeros(nincr + 1, 2);  a(1, :) = R_in;          % raggio interno attuale: colonna 1 standard, 2 mean dilatation
x_fin = zeros(3 * nnod, 2);
p_fin = zeros(nel, 2);
storia_md = cell(nincr, 1);

for md = [0 1]
    x_gl = X_gl;
    for n = 1:nincr
        lam = lam_v(n);
        res = [];
        for k = 1:maxit
            [t_gl, k_gl, fv_gl, p_el] = forze_tangente_H8_MD(x_gl, nodes, elements, materials, kc, bvol, gp, gw, md);
            R = t_gl - lam * (f_gl + fv_gl);
            res(k) = norm(R(gdl_a))/norm([lam * (f_gl(gdl_a) + fv_gl(gdl_a)); t_gl(gdl_v)]);  %#ok<SAGROW>
            if res(k) < tol
                break;
            end
            x_gl(gdl_a) = x_gl(gdl_a) - k_gl(gdl_a, gdl_a)\R(gdl_a);
        end
        if md == 1
            storia_md{n} = res;
        end
        x = reshape(x_gl, 3, [])';
        a(n + 1, md + 1) = mean(sqrt(x(nodi_in, 1).^2 + x(nodi_in, 2).^2));
    end
    x_fin(:, md + 1) = x_gl;
    p_fin(:, md + 1) = p_el;
end

a_es = zeros(nincr + 1, 1);  a_es(1) = R_in;
for n = 1:nincr
    a_es(n + 1) = raggio_esatto(lam_v(n) * q, mu, R_in, R_out);
end
fprintf('\n NON LINEARE (nu = %.4f): raggio interno a/A\n    q      standard   mean dil.   esatta\n', nu);
fprintf(' %5.2f   %9.4f   %9.4f   %7.4f\n', [q * (0:nincr)/nincr; a(:, 1)'/R_in; a(:, 2)'/R_in; a_es'/R_in]);

%% 4. Grafici
figure('Name', 'Locking lineare', 'Color', 'w');
semilogx(0.5 - tab(:, 1), tab(:, 3), 'o-', 'LineWidth', 2); hold on;
semilogx(0.5 - tab(:, 1), tab(:, 4), 's-', 'LineWidth', 2);
yline(1, 'k--');
set(gca, 'XDir', 'reverse');  grid on;
xlabel('0.5 - \nu');  ylabel('u_r / u_r Lamé');
legend('Hex8 standard', 'Hex8 mean dilatation', 'Lamé', 'Location', 'southwest');
title('Cilindro lineare');

figure('Name', 'Curva di carico', 'Color', 'w');
qq = q * [0, lam_v];
plot(a(:, 1)/R_in, qq, 'o-', 'LineWidth', 2); hold on;
plot(a(:, 2)/R_in, qq, 's-', 'LineWidth', 2);
plot(a_es/R_in, qq, 'k--', 'LineWidth', 1.5);
grid on;  xlabel('a / A');  ylabel('q');
legend('Hex8 standard', 'Hex8 mean dilatation', 'esatta incomprimibile', 'Location', 'southeast');
title(sprintf('Cilindro non lineare, \\nu = %.4f', nu));

figure('Name', 'Pressione', 'Color', 'w');
titoli = {'standard', 'mean dilatation'};
for md = [0 1]
    subplot(1, 2, md + 1);
    plot_campo_H8(nodes, elements, x_fin(:, md + 1) - X_gl, 1, p_fin(:, md + 1), 'p');
    view(0, 90);
    title([titoli{md + 1}, ': deformata (amp = 1) e pressione']);
end

plot_residuo(storia_md, tol);


%% Soluzione esatta del cilindro incomprimibile (equilibrio radiale con J = 1)
function a = raggio_esatto(q, mu, A, B)
% raggio interno attuale a, neo-Hookeano incomprimibile in deformazione piana, carico morto q:
% q A/a = mu * int_a^b (lam^2 - lam^-2)/r dr,   lam = r/sqrt(r^2 - a^2 + A^2),   b = sqrt(B^2 + a^2 - A^2)

f_a = @(a) mu * integral(@(r) ((r./sqrt(r.^2 - a^2 + A^2)).^2 - (r./sqrt(r.^2 - a^2 + A^2)).^(-2))./r, ...
                        a, sqrt(B^2 + a^2 - A^2)) - q * A/a;
a = fzero(f_a, [A * (1 + 1e-9), 3 * A]);
end
