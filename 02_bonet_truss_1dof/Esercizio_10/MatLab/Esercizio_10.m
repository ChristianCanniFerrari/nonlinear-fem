%% Esercizio 10 - Traliccio di Bonet: controllo di forza e arc-length
clear; clc; close all;

%% 1. Modello (Box 1.2 di Bonet)
d = 2500; X = 2500; A0 = 100; E = 5e5;            % [mm], [mm^2], [MPa]
L0 = sqrt(X^2 + d^2); V = A0*L0; EA = E*A0;
lfun = @(x) sqrt(x.^2 + d^2);                     % lunghezza attuale
afun = @(x) V./lfun(x);                           % area attuale
sfun = @(x) E*log(lfun(x)/L0);                    % tensione (legge log)
Tfun = @(x) sfun(x).*afun(x).*x./lfun(x);         % forza interna
Kfun = @(x) afun(x)./lfun(x).*(E - 2*sfun(x)).*(x./lfun(x)).^2 ...
            + sfun(x).*afun(x)./lfun(x);          % rigidezza tangente

%% 2. Controllo di forza: Newton a incrementi di carico
nincr = 30; dF = -8e5; tol = 1e-10;
x = X; F = 0;                                     % equilibrio scarico
xs = X; Fs = 0;                                   % punti convergenti
for i = 1:nincr
    F = F + dF;                                   % nuovo carico
    fprintf('inc %2d  F/EA = %+.3f   |R/F| =', i, F/EA);
    for k = 1:30
        R = Tfun(x) - F;                          % residuo
        fprintf(' %.0e', abs(R/F));
        if abs(R/F) < tol, break; end             % convergenza
        x = x - R/Kfun(x);                        % passo di Newton
    end
    fprintf('\n');
    if ~(abs(R/F) < tol)                          % vero anche se R e' NaN
        fprintf('   -> nessuna convergenza: oltre un punto limite\n');
        break
    end
    xs(end+1) = x; Fs(end+1) = F;                 %#ok<SAGROW>
end

%% 3. Arc-length
Fb = -8e5; c = EA/L0; s = 0.05*EA;
x = X; lam = 0;                                   % equilibrio scarico
dxp = 0; dlp = 1;                                 % passo precedente fittizio
xa = x; lama = lam;                               % punti convergenti
for n = 1:200
    xn = x; lamn = lam;                           % centro della circonferenza
    t = [Fb; Kfun(xn)];                           % predittore: tangente
    t = s*t/hypot(c*t(1), Fb*t(2));               % lunghezza s
    if c^2*t(1)*dxp + Fb^2*t(2)*dlp < 0           % verso: avanti
        t = -t;
    end
    x = xn + t(1); lam = lamn + t(2);             % punto predetto
    rE = []; rA = [];                             % storia dei residui
    for k = 1:30                                  % correttore: Newton 2x2
        R = [Tfun(x) - lam*Fb;
             (c*(x - xn))^2 + (Fb*(lam - lamn))^2 - s^2];
        rE(k) = abs(R(1))/s; rA(k) = abs(R(2))/s^2;   %#ok<SAGROW>
        if rE(k) < tol && rA(k) < tol, break; end
        J = [Kfun(x),          -Fb;
             2*c^2*(x - xn),   2*Fb^2*(lam - lamn)];
        dy = -J\R;
        x = x + dy(1); lam = lam + dy(2);         % passo di Newton
    end
    if n <= 3 || mod(n, 10) == 0 || k > 4         % stampa alcuni passi
        fprintf('passo %2d  F/EA = %+.4f   E:', n, lam*Fb/EA);
        fprintf(' %.0e', rE); fprintf('   | arco:'); fprintf(' %.0e', rA);
        fprintf('\n');
    end
    dxp = x - xn; dlp = lam - lamn;               % memoria del passo
    xa(end+1) = x; lama(end+1) = lam;             %#ok<SAGROW>
    if abs(x) > 4*L0, break; end                  % fine percorso
end
Fa = lama*Fb;                                     % carico vero
fprintf('%d passi;  F/EA da %+.4f a %+.4f\n', n, min(Fa)/EA, max(Fa)/EA);

%% 4. Confronto
xc = linspace(-4.2*L0, 1.2*L0, 601);
subplot(1, 2, 1);
plot(xc/L0, Tfun(xc)/EA, 'k-', xa/L0, Fa/EA, 'b.', xs/L0, Fs/EA, 'ro');
grid on; xlabel('x/L_0'); ylabel('F/EA');
legend('curva F = T(x)', 'arc-length', 'controllo di forza');
subplot(1, 2, 2);
plot(0:n, lama, 'b.-'); grid on; xlabel('passo'); ylabel('\lambda');
