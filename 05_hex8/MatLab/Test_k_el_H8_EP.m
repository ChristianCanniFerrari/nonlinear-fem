clear; clc;                                    % pulizia
addpath('function');                           % cartella con le funzioni

%% Controllo della tangente del Hex8 elastoplastico contro le differenze finite
[gp, gw] = Gauss(-1, 1, 2);                    % 2 punti di Gauss per direzione

X = [ 0     0     0                            % esaedro distorto
      2.2   0.1  -0.1
      2.0   1.3   0.2
     -0.2   1.1   0
      0.1  -0.2   0.9
      2.1   0     1.2
      2.3   1.4   1.0
      0     1.2   1.1];

U = [ 0.3 -0.5  0.2                            % forma dello spostamento
      0.8  0.1 -0.4
     -0.2  0.6  0.3
      0.5  0.2 -0.7
     -0.6  0.4  0.1
      0.2 -0.3  0.9
      0.7  0.5  0.2
     -0.4 -0.1  0.6];

x1 = X + 0.10 * U;                             % configurazione del passo n
x2 = X + 0.15 * U;                             % configurazione del passo n + 1

invCp0 = repmat(eye(3), 1, 1, 8);              % stato iniziale: C_p^-1 = I ...
ep0 = zeros(8, 1);                             % ... e deformazione plastica nulla
h = 1e-6;                                      % passo delle differenze finite

ty0_v = [1e9, 20];                             % snervamento altissimo (elastico) e basso (plastico)
nomi = {'elastico', 'plastico'};
for j = 1:2
    info_el = [1000, 0.3, ty0_v(j), 50];       % [E, nu, ty0, H]

    % passo n: si arriva in x1 e si prende lo stato aggiornato (come a convergenza nel main)
    [~, ~, ~, invCp1, ep1] = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, x1, invCp0, ep0);

    % passo n + 1: tangente in x2 con lo stato del passo n fissato
    [k, ~, ~, ~, ep2] = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, x2, invCp1, ep1);

    k_fd = zeros(24);                          % tangente per differenze finite
    for c = 1:24
        xp = reshape(x2', [], 1);  xm = xp;    % x + h e x - h nel gdl c
        xp(c) = xp(c) + h;  xm(c) = xm(c) - h;
        [~, tp] = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, reshape(xp, 3, [])', invCp1, ep1);   % forze interne in x + h
        [~, tm] = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, reshape(xm, 3, [])', invCp1, ep1);   % forze interne in x - h
        k_fd(:, c) = (tp - tm)/(2 * h);        % colonna c della derivata
    end
    fprintf('%s: punti plastici nel passo n+1 = %d/8,  |K - K_diff.finite|/|K| = %.1e,  |K - K^T|/|K| = %.1e\n', ...
            nomi{j}, sum(ep2 > ep1), norm(k - k_fd)/norm(k), norm(k - k')/norm(k));
end
