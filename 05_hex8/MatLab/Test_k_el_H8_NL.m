clear; clc;
addpath('function');

%% Passo 3: controlli sull'elemento Hex8 a deformazioni finite
[gp, gw] = Gauss(-1, 1, 2);
info_el = [1000, 0.3];

X = [ 0     0     0                            % esaedro distorto del passo 1
      2.2   0.1  -0.1
      2.0   1.3   0.2
     -0.2   1.1   0
      0.1  -0.2   0.9
      2.1   0     1.2
      2.3   1.4   1.0
      0     1.2   1.1];

%% 1. Configurazione iniziale: tangente = rigidezza lineare, forze interne nulle
k_lin = k_el_H8(info_el, 0, 0, 0, gp, gw, X);
[k0, t0] = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, X);
fprintf('1. x = X:  |K - K_lin|/|K_lin| = %.1e,   max|T| = %.1e\n', norm(k0 - k_lin)/norm(k_lin), max(abs(t0)));

%% 2. Rotazione rigida finita (Rodrigues, 60 gradi attorno all'asse n) piu' traslazione
th = pi/3;
n = [1; 2; 3]/sqrt(14);
nx = [0 -n(3) n(2); n(3) 0 -n(1); -n(2) n(1) 0];
Q = eye(3) + sin(th) * nx + (1 - cos(th)) * nx * nx;
x = X * Q' + [1 -2 0.5];
[~, t_rot] = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, x);
u = reshape((x - X)', [], 1);
fprintf('2. rotazione rigida di 60 gradi:  max|T| = %.1e   (il lineare darebbe max|K u| = %.1f)\n', max(abs(t_rot)), max(abs(k_lin * u)));

%% 3. Configurazione deformata qualsiasi: tangente analitica contro differenze finite
x = X + 0.15 * [ 0.3 -0.5  0.2
                 0.8  0.1 -0.4
                -0.2  0.6  0.3
                 0.5  0.2 -0.7
                -0.6  0.4  0.1
                 0.2 -0.3  0.9
                 0.7  0.5  0.2
                -0.4 -0.1  0.6];
k = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, x);
h = 1e-6;
k_fd = zeros(24);
for c = 1:24
    xp = reshape(x', [], 1);  xm = xp;
    xp(c) = xp(c) + h;  xm(c) = xm(c) - h;
    [~, tp] = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, reshape(xp, 3, [])');
    [~, tm] = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, reshape(xm, 3, [])');
    k_fd(:, c) = (tp - tm)/(2 * h);
end
fprintf('3. deformata qualsiasi:  |K - K_diff.finite|/|K| = %.1e,   |K - K^T|/|K| = %.1e\n', norm(k - k_fd)/norm(k), norm(k - k')/norm(k));
