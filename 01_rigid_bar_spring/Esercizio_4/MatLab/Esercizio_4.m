%% Esercizio 4 - Mensola con molla: modello linearizzato ed errore relativo
clear; clc; close all;

theta = linspace(0, 1.45, 400);
qNL  = theta./cos(theta);                  % non lineare
qLIN = theta;                              % linearizzato (cos(theta) ~ 1)

% errore relativo sul carico: (F_NL - F_L)/F_L = 1/cos(theta) - 1
err = (1./cos(theta) - 1)*100;
errLim = 5;                                % errore limite [%]
thetaLim = acos(1/(1 + errLim/100));
fprintf('errore del %d%%: theta = %.4f rad = %.2f gradi\n', errLim, thetaLim, rad2deg(thetaLim));

figure;
subplot(1, 2, 1);
plot(theta, qNL, 'LineWidth', 1.5); hold on;
plot(theta, qLIN, '--', 'LineWidth', 1.5);
grid on;
xlabel('\theta [rad]'); ylabel('q = FL/K');
legend('non lineare', 'linearizzato', 'Location', 'northwest');

subplot(1, 2, 2);
plot(theta, err, 'LineWidth', 1.5); hold on;
plot(theta, 50*theta.^2, ':', 'LineWidth', 1.2);     % stima per piccole rotazioni
yline(errLim, ':');
plot(thetaLim, errLim, 'o');
grid on; xlim([0 1.4]); ylim([0 60]);
xlabel('\theta [rad]'); ylabel('errore relativo su F [%]');
legend('esatto', 'stima 50\theta^2', 'Location', 'northwest');
