clear; clc;
addpath('function');

%% Controlli sull'elemento Hex8 quasi incomprimibile, standard e mean dilatation
[gp, gw] = Gauss(-1, 1, 2);

X = [ 0     0     0                            % esaedro distorto del passo 1
      2.2   0.1  -0.1
      2.0   1.3   0.2
     -0.2   1.1   0
      0.1  -0.2   0.9
      2.1   0     1.2
      2.3   1.4   1.0
      0     1.2   1.1];

x = X + 0.15 * [ 0.3 -0.5  0.2                 % deformata del passo 3
                 0.8  0.1 -0.4
                -0.2  0.6  0.3
                 0.5  0.2 -0.7
                -0.6  0.4  0.1
                 0.2 -0.3  0.9
                 0.7  0.5  0.2
                -0.4 -0.1  0.6];

%% 1. Configurazione iniziale: lo standard coincide con il Hex8 lineare (lambda = kappa - 2 mu/3)
info_el = [1000, 0.3];
k_lin = k_el_H8(info_el, 0, 0, 0, gp, gw, X);
[k0, t0] = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, X, 0);
fprintf('1. x = X, standard:  |K - K_lin|/|K_lin| = %.1e,   max|T| = %.1e\n', norm(k0 - k_lin)/norm(k_lin), max(abs(t0)));

%% 2. Tangente analitica contro differenze finite, per i due elementi
h = 1e-6;
for md = [0 1]
    [k, ~, ~, p] = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, x, md);
    k_fd = zeros(24);
    for c = 1:24
        xp = reshape(x', [], 1);  xm = xp;
        xp(c) = xp(c) + h;  xm(c) = xm(c) - h;
        [~, tp] = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, reshape(xp, 3, [])', md);
        [~, tm] = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, reshape(xm, 3, [])', md);
        k_fd(:, c) = (tp - tm)/(2 * h);
    end
    fprintf('2. md = %d:  |K - K_diff.finite|/|K| = %.1e,   |K - K^T|/|K| = %.1e,   p_el = %.2f\n', ...
            md, norm(k - k_fd)/norm(k), norm(k - k')/norm(k), p);
end

%% 3. Quasi incomprimibile: quante rigidezze "dell'ordine di kappa" ha l'elemento in x = X
info_el = [1000, 0.4999];
mu = info_el(1)/(2 * (1 + info_el(2)));
for md = [0 1]
    k = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, X, md);
    lam = eig((k + k')/2);
    fprintf('3. md = %d, nu = 0.4999:  autovalori nulli = %d,   autovalori > 100 mu = %d\n', ...
            md, sum(abs(lam) < 1e-8 * max(lam)), sum(lam > 100 * mu));
end
