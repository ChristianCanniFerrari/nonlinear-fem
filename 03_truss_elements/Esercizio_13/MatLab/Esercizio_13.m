%% Esercizio 13 - Mensola a traliccio con carico assiale (slide): arc-length
clear; clc; close all;
addpath('Funzioni');
%% 1. Lettura dei dati
nome = 'Mensola_assiale';
cartella = fullfile('dati', nome);
nodes = load(fullfile(cartella, ['nodes_', nome, '.txt']));
elements = load(fullfile(cartella, ['elements_', nome, '.txt']));
bc = load(fullfile(cartella, ['bc_', nome, '.txt']));
loads = load(fullfile(cartella, ['loads_', nome, '.txt']));
ndim = size(nodes, 2) - 1;                     % dimensione del problema
nnod = size(nodes, 1);                         % numero di nodi
nload = loads(:, 1);                           % nodi caricati
%% 2. Carichi, vincoli e parametri
f_ax = carichi(loads, ndim, nnod);             % compressione: P = lam*Pcr
f_tr = zeros(ndim*nnod, 1);
f_tr(ndim*nload) = abs(loads(:, 2));           % forza trasversale (verso +y)
[gdl_a, gdl_v, u_v] = vincoli(bc, ndim, nnod); % gdl liberi e vincolati
X_gl = reshape(nodes(:, 2:end)', [], 1);
Lt = max(nodes(:, 2)) - min(nodes(:, 2));      % lunghezza della trave
imperf = [0.01, 0.001];                        % imperfezione: e*P trasversale
ds = 0.04;  nmax = 1000;  tol = 1e-7;
for e = imperf
    f_gl = f_ax + e*f_tr;                      % carico di riferimento
    nF = norm(f_gl);  c = nF/Lt;  s = ds*nF;   % scale del vincolo d'arco
    x_gl = X_gl;                               % configurazione iniziale
    x_gl(gdl_v) = X_gl(gdl_v) + u_v;           % spostamenti imposti
    %% 3. Arc-length
    lam = 0;                                   % fattore di carico nullo
    dup = zeros(numel(gdl_a), 1);  dlp = 1;    % passo precedente fittizio
    out = [0, 0];                              % v/L,  P/Pcr
    fprintf('imperfezione %.3f\npasso   P/Pcr    |R_E|/s  |  |R_arco|/s^2\n', e);
    for n = 1:nmax
        x_n = x_gl(gdl_a);  lam_n = lam;       % centro della sfera
        [~, k_gl] = forze_tangente(x_gl, X_gl, elements, ndim);
        tu = k_gl(gdl_a, gdl_a)\f_gl(gdl_a);  tl = 1;    % 1. predittore tangente
        sc = s/hypot(c*norm(tu), nF*tl);                 %    lunghezza s
        tu = sc*tu;  tl = sc*tl;
        if c^2*(tu'*dup) + nF^2*tl*dlp < 0               % 2. verso
            tu = -tu;  tl = -tl;
        end
        x_gl(gdl_a) = x_n + tu;  lam = lam_n + tl;       % punto predetto
        %% 4. Correttore di Newton
        rE = [];  rA = [];                               % storia dei residui
        for k = 1:30
            [t_gl, k_gl] = forze_tangente(x_gl, X_gl, elements, ndim);
            du = x_gl(gdl_a) - x_n;
            R = [t_gl(gdl_a) - lam*f_gl(gdl_a);         % residuo (n+1)x1
                 c^2*(du'*du) + nF^2*(lam - lam_n)^2 - s^2];
            rE(k) = norm(R(1:end-1))/s;                  %#ok<SAGROW>
            rA(k) = abs(R(end))/s^2;                     %#ok<SAGROW>
            if rE(k) < tol && rA(k) < tol, break; end    % convergenza
            J = [k_gl(gdl_a, gdl_a),  -f_gl(gdl_a);     % jacobiano orlato
                 2*c^2*du',           2*nF^2*(lam - lam_n)];
            dy = -J\R;                                   % passo di Newton
            x_gl(gdl_a) = x_gl(gdl_a) + dy(1:end-1);
            lam = lam + dy(end);
        end
        if n <= 3 || mod(n, 20) == 0 || k > 4            % stampa alcuni passi
            fprintf('%4d   %7.3f   E:', n, lam);  fprintf(' %.0e', rE);
            fprintf('   | arco:');                fprintf(' %.0e', rA);
            fprintf('\n');
        end
        if rE(k) >= tol || rA(k) >= tol
            fprintf('   -> nessuna convergenza al passo %d\n', n);  break
        end
        dup = x_gl(gdl_a) - x_n;  dlp = lam - lam_n;     % memoria del passo
        v = mean(x_gl(ndim*nload) - X_gl(ndim*nload));   % spostamento trasversale
        out(end+1, :) = [v/Lt, lam];                     %#ok<SAGROW>
        if v/Lt > 0.8, break; end                        % fine percorso
    end
    %% 5. Tabella e grafico
    fprintf('imperfezione %.3f: %d passi\n   v/L     P/Pcr\n', e, n);
    for vv = [0.05 0.1 0.2 0.4 0.6 0.72]
        [~, i] = min(abs(out(:, 1) - vv));               % punto piu' vicino
        fprintf('%7.3f   %9.4f\n', out(i, 1), out(i, 2));
    end
    plot(out(:, 1), out(:, 2), 'LineWidth', 2);  hold on;
end
grid on;  xlabel('v / L');  ylabel('P / P_{cr}');
legend('imperfezione 0.01', 'imperfezione 0.001');
