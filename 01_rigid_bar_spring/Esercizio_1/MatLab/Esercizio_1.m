%% Esercizio 1 - Mensola con molla: relazione di equilibrio nel piano (theta, q)
clear; clc; close all;

% Equilibrio nella configurazione deformata: F*L*cos(theta) = K*theta
% Forma adimensionale (q = F*L/K):  R(theta, q) = q*cos(theta) - theta = 0

%% 1) Curva di livello R = 0: si traccia la relazione senza risolverla
[T, Q] = meshgrid(linspace(-pi/2, pi/2, 400), linspace(-12, 12, 400));
R = Q.*cos(T) - T;

figure;
subplot(1, 2, 1);
contour(T, Q, R, [0 0], 'LineWidth', 1.5);
grid on;
xlabel('\theta [rad]'); ylabel('q = FL/K');
title('R(\theta, q) = 0 per -\pi/2 < \theta < \pi/2');

%% 2) Forma esplicita q = theta/cos(theta) su un intervallo troppo ampio
theta = linspace(0, 2*pi, 2000);
q = theta./cos(theta);

subplot(1, 2, 2);
plot(theta, q, 'LineWidth', 1.2);
hold on;
xline(pi/2, ':'); xline(3*pi/2, ':');      % asintoti: cos(theta) = 0
grid on; ylim([-30 30]);
xlabel('\theta [rad]'); ylabel('q = FL/K');
title('q = \theta/cos\theta per 0 < \theta < 2\pi');
