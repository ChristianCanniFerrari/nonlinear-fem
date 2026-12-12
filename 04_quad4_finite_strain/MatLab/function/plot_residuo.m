function plot_residuo(storia, tol)

nincr = numel(storia);         % Definisce il numero di incrementi
colori = turbo(nincr);        

figure('Name', 'Residuo di Newton', 'Color', 'w');
hold on; grid on; box on;

set(gca, 'YScale', 'log');

for n = 1:nincr
    r = storia{n};         % Salva il valore del residuo n-esimo

    if isempty(r)          % Se vuoto salta
        continue;
    end

    plot(0 : numel(r) - 1, r, 'o-', 'Color', colori(n, :), 'LineWidth', 1.2);      % Plotta il residuo i-esimo
end

yline(tol, 'k--', 'tol');
xlabel('iterazioni k');
ylabel('|R| / |F|');

colormap(turbo(nincr));
cb = colorbar;
caxis([0.5, nincr + 0.5]);
ylabel(cb, 'incremento');

fprintf('\n incr  p = log(r_{k + 1}/log{r_k}   (solo per r_k < 0.1)) \n');    % Stampa a schermo
for n = 1:nincr      
    r = storia{n};                                 % Residuo n-esimo
    k = find(r(1:end - 1) < 1e-1);                        
    p = log10(r(k + 1))./log10(r(k));              % Calcola la pendenza (deve essere quadratica p = 2)
    fprintf(' %4d ', n);
    fprintf(' %5.2f', p);
    fprintf('\n');
end