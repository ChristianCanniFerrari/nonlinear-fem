%% Esercizio 9 - Colonna perfetta: soluzione non lineare e soluzione linearizzata
clear; clc; close all;

theta = linspace(1e-4, 2.8, 500);

%% Non lineare: rami non banali lambda = theta/sin(theta)
lambdaNL = theta./sin(theta);

%% Linearizzazione (sin(theta) ~ theta): (lambda - 1)*theta = 0
%  => theta = 0 per ogni lambda, oppure lambda = 1 per ogni theta

figure; hold on;
plot(theta, lambdaNL, 'LineWidth', 1.5);
plot(-theta, lambdaNL, 'LineWidth', 1.5);
plot([-theta(end) theta(end)], [1 1], '--', 'LineWidth', 1.5);   % linearizzato: lambda = 1
plot([0 0], [0 4], 'k:', 'LineWidth', 1.5);                     % ramo fondamentale theta = 0
plot(theta, 1 + theta.^2/6, 'k-.', 'LineWidth', 1);              % sviluppo 1 + theta^2/6
grid on; ylim([0 4]);
xlabel('\theta [rad]'); ylabel('\lambda = PL/K');
legend('non lineare, \theta > 0', 'non lineare, \theta < 0', 'linearizzato: \lambda = 1', ...
       'ramo fondamentale \theta = 0', '1 + \theta^2/6', 'Location', 'north');
