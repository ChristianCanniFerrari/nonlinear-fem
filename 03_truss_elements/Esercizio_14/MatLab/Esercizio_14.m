%% Esercizio 14 - Telaio a L reticolare (slide, Bonet par. 3.7.2): arc-length
clear; clc; close all;
addpath('Funzioni');
%% 1. Lettura dei dati
nome = 'Telaio';
cartella = fullfile('dati', nome);
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
ndim = size(nodes, 2) - 1;                     % dimensione del problema
nnod = size(nodes, 1);                         % numero di nodi
%% 2. Carichi, vincoli e configurazione iniziale
f_gl = carichi(loads, ndim, nnod);             % F = lam*100 N verso il basso
[gdl_a, gdl_v, u_v] = vincoli(bc, ndim, nnod); % gdl liberi e vincolati
X_gl = reshape(nodes(:, 2:end)', [], 1);
x_gl = X_gl;                                   % configurazione iniziale
x_gl(gdl_v) = X_gl(gdl_v) + u_v;               % spostamenti imposti
Lt = max(nodes(:, 2)) - min(nodes(:, 2));      % luce del telaio
gdlF = ndim*loads(1, 1);                       % gdl verticale del nodo caricato
ds = 0.1;  nmax = 2000;  tol = 1e-7;  Fstop = 800;   % stop: F > 800 N
nF = norm(f_gl);  c = nF/Lt;  s = ds*nF;       % scale del vincolo d'arco
%% 3. Arc-length
lam = 0;                                       % fattore di carico nullo
dup = zeros(numel(gdl_a), 1);  dlp = 1;        % passo precedente fittizio
xs = x_gl;                                     % configurazioni convergenti
out = [0, 0];                                  % v [mm],  F [N]
fprintf('passo    F [N]    |R_E|/s  |  |R_arco|/s^2\n');
for n = 1:nmax
    x_n = x_gl(gdl_a);  lam_n = lam;           % centro della sfera
    [~, k_gl] = forze_tangente(x_gl, X_gl, elements, ndim);
    tu = k_gl(gdl_a, gdl_a)\f_gl(gdl_a);  tl = 1;        % 1. predittore tangente
    sc = s/hypot(c*norm(tu), nF*tl);                     %    lunghezza s
    tu = sc*tu;  tl = sc*tl;
    if c^2*(tu'*dup) + nF^2*tl*dlp < 0                   % 2. verso
        tu = -tu;  tl = -tl;
    end
    x_gl(gdl_a) = x_n + tu;  lam = lam_n + tl;           % punto predetto
    %% 4. Correttore di Newton
    rE = [];  rA = [];                                   % storia dei residui
    for k = 1:30
        [t_gl, k_gl] = forze_tangente(x_gl, X_gl, elements, ndim);
        du = x_gl(gdl_a) - x_n;
        R = [t_gl(gdl_a) - lam*f_gl(gdl_a);             % residuo (n+1)x1
             c^2*(du'*du) + nF^2*(lam - lam_n)^2 - s^2];
        rE(k) = norm(R(1:end-1))/s;                      %#ok<SAGROW>
        rA(k) = abs(R(end))/s^2;                         %#ok<SAGROW>
        if rE(k) < tol && rA(k) < tol, break; end        % convergenza
        J = [k_gl(gdl_a, gdl_a),  -f_gl(gdl_a);         % jacobiano orlato
             2*c^2*du',           2*nF^2*(lam - lam_n)];
        dy = -J\R;                                       % passo di Newton
        x_gl(gdl_a) = x_gl(gdl_a) + dy(1:end-1);
        lam = lam + dy(end);
    end
    if n <= 3 || mod(n, 20) == 0 || k > 4                % stampa alcuni passi
        fprintf('%4d  %+9.2f   E:', n, -lam*f_gl(gdlF));  fprintf(' %.0e', rE);
        fprintf('   | arco:');                           fprintf(' %.0e', rA);
        fprintf('\n');
    end
    if rE(k) >= tol || rA(k) >= tol
        fprintf('   -> nessuna convergenza al passo %d\n', n);  break
    end
    dup = x_gl(gdl_a) - x_n;  dlp = lam - lam_n;         % memoria del passo
    xs(:, end+1) = x_gl;                                 %#ok<SAGROW>
    out(end+1, :) = [X_gl(gdlF) - x_gl(gdlF), -lam*f_gl(gdlF)];  %#ok<SAGROW>
    if out(end, 2) > Fstop, break; end                   % fine percorso
end
%% 5. Punti notevoli, percorso e deformate
v = out(:, 1);                                 % abbassamento sotto il carico
F = out(:, 2);                                 % forza verso il basso
i1 = find(diff(F) < 0, 1);                     % primo massimo di F
i2 = find(diff(v) < 0, 1);                     % primo massimo di v
[~, i3] = min(F);                              % minimo di F
ip = [i1, i2, i3, numel(F)];
nomi = {'punto limite (max F)', 'inizio snap-back (max v)', 'minimo di F', 'fine'};
fprintf('%d passi\n%-28s %9s %9s\n', n, 'punto', 'v [mm]', 'F [N]');
for j = 1:4
    fprintf('%-28s %9.2f %9.1f\n', nomi{j}, v(ip(j)), F(ip(j)));
end
figure;
plot(v, F, '-', v(ip), F(ip), 'o', 'LineWidth', 2, 'MarkerSize', 5);  grid on;
xlabel('abbassamento sotto il carico [mm]');  ylabel('F [N]');
figure;
for j = 1:4
    subplot(2, 2, j);
    plot_deformata(nodes, elements, xs(:, ip(j)) - X_gl, 1);
    title(nomi{j});
end
