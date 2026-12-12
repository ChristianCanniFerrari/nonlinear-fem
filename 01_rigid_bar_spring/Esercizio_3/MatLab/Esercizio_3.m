%% Esercizio 3 - Mensola con molla: controllo di forza con Newton-Raphson
clear; clc; close all;

thetaMax = 1.45;
qMax = thetaMax/cos(thetaMax);
qN = linspace(0, qMax, 80);                % carichi assegnati
thetaN = zeros(size(qN));                  % rotazioni calcolate (theta = 0 per q = 0)
nIt = zeros(size(qN));                     % iterazioni di Newton per ogni carico
tol = 1e-12; maxIt = 50;

for i = 2:length(qN)
    q = qN(i);
    x = thetaN(i-1);                       % punto di partenza: soluzione al carico precedente
    for n = 1:maxIt
        R  = q*cos(x) - x;                 % residuo
        dR = -q*sin(x) - 1;                % derivata del residuo
        dx = -R/dR;
        x = x + dx;
        if abs(dx) < tol, break; end
    end
    thetaN(i) = x;
    nIt(i) = n;
end
fprintf('iterazioni di Newton per carico: massimo %d, media %.1f\n', max(nIt), mean(nIt(2:end)));

%% Confronto con la curva di livello R = 0 (Es. 1) e con il controllo di spostamento (Es. 2)
theta = linspace(0, thetaMax, 300);
[T, Q] = meshgrid(theta, linspace(0, qMax, 300));

figure;
contour(T, Q, Q.*cos(T) - T, [0 0], 'LineWidth', 4, 'LineColor', [0.8 0.8 0.8]);
hold on;
plot(theta, theta./cos(theta), '--', 'LineWidth', 1.5);
plot(thetaN, qN, 'o');
grid on;
xlabel('\theta [rad]'); ylabel('q = FL/K');
legend('curva R = 0 (Es. 1)', 'controllo di spostamento (Es. 2)', ...
       'controllo di forza, Newton', 'Location', 'northwest');
