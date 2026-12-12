%% Esercizio 7 (bis) - Colonna imperfetta: i due rami e il confronto con il sistema perfetto
clear; clc; close all;

theta0 = 0.05;

%% Controllo di spostamento: ramo theta > theta0 e ramo theta < 0
thetaPos = linspace(theta0, 2.7, 600);
lambdaPos = (thetaPos - theta0)./sin(thetaPos);
thetaNeg = linspace(-2.7, -1e-3, 800);
lambdaNeg = (thetaNeg - theta0)./sin(thetaNeg);

%% Controllo di forza (Newton) a partire da theta0
lambdaCF = linspace(0, 5, 100);
thetaCF = zeros(size(lambdaCF));
thetaCF(1) = theta0;
tol = 1e-12; maxIt = 60;
for i = 2:length(lambdaCF)
    lambda = lambdaCF(i);
    x = thetaCF(i-1);
    for n = 1:maxIt
        R  = lambda*sin(x) - x + theta0;
        dR = lambda*cos(x) - 1;
        dx = -R/dR;
        x = x + dx;
        if abs(dx) < tol, break; end
    end
    thetaCF(i) = x;
end

%% Sistema perfetto: rami non banali e ramo banale
thetaP = linspace(1e-3, 2.7, 600);
lambdaP = thetaP./sin(thetaP);

figure; hold on;
grigio = [0.8 0.8 0.8];
plot([-fliplr(thetaP), NaN, thetaP], [fliplr(lambdaP), NaN, lambdaP], 'Color', grigio, 'LineWidth', 6);
plot([0 0], [0 5], 'Color', grigio, 'LineWidth', 6, 'HandleVisibility', 'off');
plot([thetaNeg, NaN, thetaPos], [lambdaNeg, NaN, lambdaPos], 'b', 'LineWidth', 2);
plot(thetaCF, lambdaCF, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'r');
grid on; box on; xlim([-3 3]); ylim([0 5]);
xlabel('\theta [rad]'); ylabel('\lambda = PL/K');
legend('perfetto', 'controllo di spostamento (\theta_0 = 0.05)', 'controllo di forza (Newton)', ...
       'Location', 'north');
