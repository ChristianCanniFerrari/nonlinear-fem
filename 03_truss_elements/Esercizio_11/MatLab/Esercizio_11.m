%% Esercizio 11 - Asta inclinata (Truss element, slide): arc-length
clear; clc; close all;

%% Dati
d = 100;      Y = 100;                 % [mm]
E = 210000;   A = 1;                   % [N/mm^2], [mm^2]
L = sqrt(d^2 + Y^2);   V = A*L;   EA = E*A;
Fb = -0.01*EA;                         % F = lambda*Fb
c = EA/L;                              % scala degli spostamenti
s = 0.01*EA;                           % lunghezza d'arco
tol = 1e-9;    nmax = 2000;
p = struct('d', d, 'L', L, 'V', V, 'E', E);

%% Arc-length
y = Y;                                 % partenza: configurazione iniziale
lam = 0;                               % fattore di carico nullo
dyp = 0;   dlp = 1;                    % passo precedente fittizio
out = [0, 0, 0, 0];                    % (Y - y)/L,  F/EA,  eps,  tau
fprintf('passo    F/EA     |R_E|/s  |  |R_arco|/s^2\n');
for n = 1:nmax
    yn = y;   lamn = lam;                          % centro della circonferenza
    [~, Kn] = asta(yn, p);                         % rigidezza nel centro
    t = [Fb; Kn];                                  % direzione tangente
    t = s*t/hypot(c*t(1), Fb*t(2));                % lunghezza s
    if c^2*t(1)*dyp + Fb^2*t(2)*dlp < 0
        t = -t;                                    % stesso verso del passo prec.
    end
    y = yn + t(1);  lam = lamn + t(2);             % punto predetto
    %% Correttore di Newton-Raphson
    rE = [];   rA = [];                            % storia dei residui
    for k = 1:30
        [Ty, K, epsl, tau] = asta(y, p);
        R = [Ty - lam*Fb;
             (c*(y - yn))^2 + (Fb*(lam - lamn))^2 - s^2];   % residuo 2x1
        rE(k) = abs(R(1))/s;                       %#ok<SAGROW>
        rA(k) = abs(R(2))/s^2;                     %#ok<SAGROW>
        if rE(k) < tol && rA(k) < tol, break; end  % convergenza
        J = [K,                 -Fb;
             2*c^2*(y - yn),    2*Fb^2*(lam - lamn)];       % jacobiano
        dy = -J\R;                                 % passo di Newton
        y = y + dy(1);    lam = lam + dy(2);
    end
    if n <= 5 || mod(n, 20) == 0                   % stampa solo alcuni passi
        fprintf('%4d   %+8.4f   E:', n, -lam*Fb/EA);  fprintf(' %.0e', rE);
        fprintf('   | arco:');                        fprintf(' %.0e', rA);
        fprintf('\n');
    end
    if rE(k) >= tol || rA(k) >= tol
        fprintf('   -> nessuna convergenza al passo %d\n', n);
        break;
    end
    dyp = y - yn;    dlp = lam - lamn;             % memoria del passo
    out(end + 1, :) = [(Y - y)/L, -lam*Fb/EA, epsl, tau];  %#ok<SAGROW>
    if (Y - y)/L > 2, break; end                   % fine percorso
end

%% Tabella dei punti notevoli e grafico
fprintf('Passi arc-length: %d\n', n);
fprintf('%-24s %10s %10s %10s\n', 'punto', '(Y-y)/L', 'F/EA', 'eps');
Fprima = out(:, 2);
Fprima(out(:, 1) >= Y/L) = -inf;               % solo prima dell'orizzontale
[~, imax] = max(Fprima);
[~, imin] = min(out(:, 2));
nomi = {'massimo (punto limite)', 'minimo (punto limite)', 'fine percorso'};
ii = [imax, imin, size(out, 1)];
for j = 1:3
    fprintf('%-24s %10.4f %+10.4f %+10.4f\n', nomi{j}, out(ii(j), 1:3));
end
plot(out(:, 1), out(:, 2), '-', out(ii, 1), out(ii, 2), 'o', 'LineWidth', 2);
grid on;
xlabel('(Y-y)/L'); ylabel('F/EA');

%% Funzione locale: forza verticale e rigidezza del nodo 2
function [Ty, K, epsl, tau] = asta(y, p)
l = hypot(p.d, y);             % lunghezza attuale
epsl = log(l/p.L);             % deformazione logaritmica
tau = p.E*epsl;                % tensione di Kirchhoff
T = tau*p.V/l;                 % sforzo normale
k = p.V/l^2*(p.E - 2*tau);     % coefficiente della rigidezza
n2 = y/l;                      % componente verticale del versore
Ty = T*n2;                     % forza interna verticale
K = k*n2^2 + T/l;              % rigidezza tangente (K_bb)_22
end
