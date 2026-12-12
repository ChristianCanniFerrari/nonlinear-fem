%%   ESERCIZIO 10 BIS - Arc-length: convergenza e diverse lunghezze d'arco

%% Dati del modello
d = 2500;               X = 2500;      A0 = 100;       E = 5e5;
L0 = sqrt(X^2 + d^2);   V = A0 * L0;   EA = E * A0;

%% Funzioni del Modello
lfun = @(x) sqrt(x .^ 2 + d ^ 2);                     % l(x)
afun = @(x) V ./ lfun(x);                             % a = V/l
sfun = @(x) E * log(lfun(x) / L0);                    % sigma = E ln(l/L0)
Tfun = @(x) sfun(x) .* afun(x) .* x./lfun(x);         % T(x) = sigma a x/l
Kfun = @(x) afun(x) ./ lfun(x) .*(E - 2 * sfun(x)) .* (x./lfun(x)).^2 ...
       + sfun(x) .* afun(x) ./ lfun(x);

%% Arc-Length per diverse lunghezze d'arco
Fb = -8e5;    c = EA/L0;    tol = 1e-10;              % Dati comuni
sv   = [0.02 0.05 0.1 0.2 0.4] * EA;                  % Lunghezze d'arco
iref = 2;                                    % Stampo i residui per s = 0.05 EA
ris  = struct('xs', {}, 'lams', {}, 'nit', {}, 'storia', {});

for is = 1:numel(sv)
    s = sv(is);
    x = X;  lam = 0;                                  % Punto di partenza
    dxp = 0;  dlp = 1;                                % Passo prec. fittizio
    xs = x;  lams = lam;  nit = [];  storia = {};

    if is == iref
        fprintf('Residui per s = %.2f EA\n', s/EA);
        fprintf('passo  F/EA     r = |R_E|/s + |R_arco|/s^2   | q   | p\n');
    end

    for n = 1:2000
        xn = x;  lamn = lam;                          % Centro dell'arco
        t = [Fb; Kfun(xn)];                           % Predittore: tangente
        t = s * t / hypot(c*t(1), Fb*t(2));           % Lunghezza s

        if c^2*t(1)*dxp + Fb^2*t(2)*dlp < 0           % Verso: avanti
            t = -t;
        end

        x = xn + t(1);  lam = lamn + t(2);
        rE = [];   rA = [];   rT = [];                % Residui del passo

        for k = 1:30                                  % Correttore di Newton
            R = [Tfun(x) -  lam * Fb;
                 (c*(x - xn))^2 + (Fb*(lam - lamn))^2 - s^2];

            rE(k) = abs(R(1))/s;                      %#ok<SAGROW>
            rA(k) = abs(R(2))/s^2;                    %#ok<SAGROW>
            rT(k) = rE(k) + rA(k);                    %#ok<SAGROW> somma

            if rE(k) < tol && rA(k) < tol,  break; end

            J = [Kfun(x),          -Fb;
                 2*c^2*(x - xn),    2*Fb^2*(lam - lamn)];   % Jacobiano
            dy = -J\R;
            x = x + dy(1);   lam = lam + dy(2);
        end
        conv = rE(k) < tol && rA(k) < tol;

        if is == iref && (n <= 3 || mod(n, 10) == 0 || any(n == [8 22 74]))
            rv = rT(rT > 1e-13);                      % residui significativi
            q  = rv(2:end) ./ rv(1:end-1).^2;         % ~ costante
            p  = log(rv(3:end)./rv(2:end-1)) ./ log(rv(2:end-1)./rv(1:end-2));
            fprintf('%4d   %+8.4f   r:', n, lam*Fb/EA);   fprintf(' %.1e', rT);
            fprintf('   | q:');   fprintf(' %.2f', q);
            fprintf('   | p:');   fprintf(' %.2f', p);    fprintf('\n');
        end
        storia{n} = rT;                               %#ok<SAGROW> grafico

        if ~conv
            fprintf('   -> s = %.2f EA: non converge al passo %d\n', s/EA, n);
            break
        end

        nit(end + 1) = k - 1;                         %#ok<SAGROW> iterazioni
        dxp = x - xn;    dlp = lam - lamn;            % Aggiornamento
        xs(end + 1) = x;   lams(end + 1) = lam;       %#ok<SAGROW>

        if abs(x) > 4*L0, break; end
    end
    ris(is).xs = xs;   ris(is).lams = lams;   ris(is).nit = nit;
    ris(is).storia = storia;
end

%% Tabella di confronto
fprintf('\n  s/EA   passi   iter medie   iter max    F/EA max    F/EA min\n');
for is = 1:numel(sv)
    Fs = ris(is).lams * Fb;
    fprintf('%6.2f  %6d  %10.2f  %9d   %+9.4f   %+9.4f\n', sv(is)/EA, ...
            numel(ris(is).nit), mean(ris(is).nit), max(ris(is).nit), ...
            max(Fs)/EA, min(Fs)/EA);
end

%% Plot: un grafico per ogni lunghezza d'arco
xc  = linspace(-4.2*L0, 1.2*L0, 601);
col = lines(numel(sv));
simboli = {'o', 's', '^', 'd', 'v'};
voci = {};
figure(1);
set(gcf, 'Position', [50 50 1300 650]);
for is = 1:numel(sv)
    np = numel(ris(is).nit);
    subplot(2, 3, is);
    plot(xc/L0, Tfun(xc)/EA, 'k-', 'LineWidth', 1.5); hold on; grid on;
    plot(ris(is).xs/L0, ris(is).lams*Fb/EA, ['-' simboli{is}], ...
         'Color', col(is, :), 'MarkerFaceColor', col(is, :), 'MarkerSize', 4);
    xlabel('x / L_0');   ylabel('F/EA');
    title(sprintf('s = %.2f EA:  %d passi', sv(is)/EA, np));
    xlim([-4.5 1.2]);   ylim([-0.4 0.2]);             % stessa scala
    voci{is} = sprintf('s = %.2f EA (%d passi)', sv(is)/EA, np); %#ok<SAGROW>
end

%% Plot: tutte le s in un unico grafico (completo + zoom sui punti limite)
figure(2);
set(gcf, 'Position', [100 100 1300 480]);
finestre = {[-4.5 1.2], [-0.4 0.2];
            [-1.0 0.9], [-0.16 0.16]};
titoli = {'Confronto tra le lunghezze d''arco', 'Zoom sui punti limite'};
for ip = 1:2
    subplot(1, 2, ip);
    plot(xc/L0, Tfun(xc)/EA, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 4);
    hold on; grid on;
    for is = 1:numel(sv)
        ogni = max(1, round(0.1*EA/sv(is)));          % un simbolo ogni ~0.1
        plot(ris(is).xs/L0, ris(is).lams*Fb/EA, ['-' simboli{is}], ...
             'Color', col(is, :), 'MarkerFaceColor', col(is, :), ...
             'MarkerIndices', 1:ogni:numel(ris(is).xs));
    end
    xlim(finestre{ip, 1});   ylim(finestre{ip, 2});
    xlabel('x / L_0');   ylabel('F/EA');   title(titoli{ip});
end
legend(['curva esatta', voci], 'Location', 'northeast');

%% Plot: iterazioni per passo e convergenza al primo passo
figure(3);
set(gcf, 'Position', [150 150 1200 420]);
subplot(1, 2, 1);
for is = 1:numel(sv)
    arco = (1:numel(ris(is).nit)) * sv(is)/EA;        % arco percorso
    plot(arco, ris(is).nit, ['-' simboli{is}], 'Color', col(is, :)); hold on;
end
grid on;  xlabel('arco percorso  n s/EA');  ylabel('iterazioni di Newton');
title('Iterazioni del correttore per passo');

subplot(1, 2, 2);
for is = 1:numel(sv)
    r1 = ris(is).storia{1};
    semilogy(0:numel(r1) - 1, r1, ['-' simboli{is}], 'Color', col(is, :));
    hold on;
end
grid on;  xlabel('iterazione k');  ylabel('|R_E|/s + |R_{arco}|/s^2');
title('Convergenza di Newton al primo passo');
legend(voci, 'Location', 'best');
