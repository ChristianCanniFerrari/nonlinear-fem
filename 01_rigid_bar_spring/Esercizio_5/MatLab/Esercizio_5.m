%% Esercizio 5 - Colonna con molla, sistema perfetto: diagramma di biforcazione
clear; clc; close all;

% Equilibrio: P*L*sin(theta) = K*theta,  lambda = P*L/K
% Ramo banale:     theta = 0 per ogni lambda
% Rami non banali: lambda = theta/sin(theta)   (theta ~= 0)
theta = linspace(1e-3, 3.0, 800);          % si parte da 1e-3 per evitare la forma 0/0
lambda = theta./sin(theta);

figure; hold on;
plot(theta, lambda, 'LineWidth', 1.5);           % ramo non banale theta > 0
plot(-theta, lambda, 'LineWidth', 1.5);          % ramo non banale theta < 0 (simmetrico)
plot([0 0], [0 1], 'k-', 'LineWidth', 1.5);      % ramo banale stabile   (lambda < 1)
plot([0 0], [1 5], 'k:', 'LineWidth', 1.5);      % ramo banale instabile (lambda > 1)
plot(0, 1, 'ko', 'MarkerFaceColor', 'k');        % punto di biforcazione
grid on; ylim([0 5]);
xlabel('\theta [rad]'); ylabel('\lambda = PL/K');
legend('ramo \theta > 0', 'ramo \theta < 0', 'ramo banale stabile', ...
       'ramo banale instabile', 'biforcazione', 'Location', 'north');
