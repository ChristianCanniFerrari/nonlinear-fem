%% Controlli sulla faccia Quad4 in pressione follower (k_el_pressione)
clear; clc;
addpath('function');

[gp, gw] = Gauss(-1, 1, 2);                     % 2 x 2 punti di Gauss sulla faccia
p = 7;                                          % pressione di prova

x_f = [ 0     0     0                           % faccia distorta e non piana
        1.2   0.1   0.2
        1.1   0.9  -0.1
       -0.1   1.0   0.3];

%% 1. Tangente esatta contro differenze finite: K_p = d(-F)/dx (R = T - F)
k_es = k_el_pressione(p, gp, gw, x_f, 'esatta');                    % tangente esatta (dalla Bonet 8.22)
h = 1e-6;                                                           % passo delle differenze finite
k_fd = zeros(12);                                                   % tangente numerica
for c = 1:12
    xp = reshape(x_f', [], 1);  xm = xp;                            % coordinate in colonna
    xp(c) = xp(c) + h;  xm(c) = xm(c) - h;                          % perturbazione della coordinata c
    [~, fp] = k_el_pressione(p, gp, gw, reshape(xp, 3, [])', 'esatta');
    [~, fm] = k_el_pressione(p, gp, gw, reshape(xm, 3, [])', 'esatta');
    k_fd(:, c) = -(fp - fm)/(2 * h);                                % differenza centrata
end
fprintf('1. |K_esatta - K_diff.finite|/|K| = %.1e\n', norm(k_es - k_fd)/norm(k_es));

%% 2. La matrice del libro e' la parte simmetrica di quella esatta
k_s = k_el_pressione(p, gp, gw, x_f, 'simm');                       % matrice simmetrica (9.48-9.49)
fprintf('2. |K_simm - (K_esatta + K_esatta^T)/2|/|K| = %.1e,   |K_esatta - K_esatta^T|/|K| = %.2f\n', ...
        norm(k_s - (k_es + k_es')/2)/norm(k_es), norm(k_es - k_es')/norm(k_es));

%% 3. Superficie chiusa: le 6 facce di un esaedro distorto (normali uscenti)
X = [0 0 0; 1.1 0.1 -0.1; 1.0 1.2 0.1; -0.1 0.9 0; 0.1 -0.1 1.0; 1.0 0 1.1; 1.2 1.1 0.9; 0 1.0 1.2];
facce = [1 4 3 2; 5 6 7 8; 1 2 6 5; 3 4 8 7; 2 3 7 6; 4 1 5 8];    % antiorarie viste dall'esterno
K_es = zeros(24);  K_s = zeros(24);  F = zeros(24, 1);              % matrici e forze assemblate
for f = 1:6
    node_f = facce(f, :);                                           % nodi della faccia
    g = reshape([3*node_f - 2; 3*node_f - 1; 3*node_f], 1, []);     % loro gdl
    [ke, ff] = k_el_pressione(p, gp, gw, X(node_f, :), 'esatta');
    K_es(g, g) = K_es(g, g) + ke;                                   % assembla la tangente esatta
    K_s(g, g) = K_s(g, g) + k_el_pressione(p, gp, gw, X(node_f, :), 'simm');   % assembla la simmetrica
    F(g) = F(g) + ff;                                               % assembla le forze
end
fprintf('3. superficie chiusa: |K_esatta - K_simm| = %.1e,  |K_esatta - K_esatta^T| = %.1e,  |risultante| = %.1e\n', ...
        norm(K_es - K_s), norm(K_es - K_es'), norm(sum(reshape(F, 3, []), 2)));
