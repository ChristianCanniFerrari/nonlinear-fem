%% Esercizio 7 - Colonna con molla, sistema imperfetto: controllo di spostamento e di forza
clear; clc; close all;

theta0 = 0.08;                             % difetto iniziale [rad]
% Equilibrio: P*L*sin(theta) = K*(theta - theta0)
% Residuo:    R(theta; lambda) = lambda*sin(theta) - theta + theta0

%% Controllo di spostamento: si assegna theta, lambda e' esplicito
theta = linspace(theta0, 2.5, 500);
lambdaCS = (theta - theta0)./sin(theta);

%% Controllo di forza: si assegna lambda, theta con Newton-Raphson
lambdaCF = linspace(0, 2.5, 220);
thetaCF = zeros(size(lambdaCF));
thetaCF(1) = theta0;                       % a carico nullo theta = theta0
tol = 1e-12; maxIt = 60;
for i = 2:length(lambdaCF)
    lambda = lambdaCF(i);
    x = thetaCF(i-1);                      % punto di partenza: soluzione precedente
    for n = 1:maxIt
        R  = lambda*sin(x) - x + theta0;
        dR = lambda*cos(x) - 1;
        dx = -R/dR;
        x = x + dx;
        if abs(dx) < tol, break; end
    end
    thetaCF(i) = x;
end

figure;
plot(theta, lambdaCS, 'LineWidth', 1.5); hold on;
plot(thetaCF, lambdaCF, 'o');
grid on;
xlabel('\theta [rad]'); ylabel('\lambda = PL/K');
legend('controllo di spostamento', 'controllo di forza (Newton)', 'Location', 'northwest');

%% Sensibilita' al difetto: theta0 sempre piu' piccolo
figure; hold on;
for th0 = [0.15 0.08 0.03]
    th = linspace(th0, 2.5, 500);
    plot(th, (th - th0)./sin(th), 'LineWidth', 1.3);
end
th = linspace(1e-3, 2.5, 500);
plot(th, th./sin(th), 'k--', 'LineWidth', 1.3);  % sistema perfetto
yline(1, ':');
grid on;
xlabel('\theta [rad]'); ylabel('\lambda = PL/K');
legend('\theta_0 = 0.15', '\theta_0 = 0.08', '\theta_0 = 0.03', 'perfetto (\theta_0 = 0)', ...
       'Location', 'northwest');
