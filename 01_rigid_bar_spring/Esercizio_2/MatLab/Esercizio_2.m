%% Esercizio 2 - Mensola con molla: controllo di spostamento
clear; clc; close all;

% Si assegna la rotazione theta e si calcola il carico che la produce:
% q = F*L/K = theta/cos(theta)
theta = linspace(0, 1.45, 250);            % rotazioni assegnate (theta < pi/2)
q = theta./cos(theta);

figure;
plot(theta, q, 'LineWidth', 1.5);
hold on;
xline(pi/2, ':');                          % asintoto: asta verticale
grid on;
xlabel('\theta [rad]'); ylabel('q = FL/K');
title('Controllo di spostamento');
