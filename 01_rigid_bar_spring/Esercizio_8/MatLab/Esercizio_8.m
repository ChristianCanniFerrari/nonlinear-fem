%% Esercizio 8 - Colonna imperfetta: soluzione non lineare e soluzione linearizzata
clear; clc; close all;

theta0 = 0.08;
% Linearizzazione (sin(theta) ~ theta):  lambda*theta - theta + theta0 = 0
%   => theta_LIN = theta0/(1 - lambda), definita solo per lambda < 1

%% Non lineare: controllo di forza con Newton (anche oltre lambda = 1)
lambda = linspace(0, 1.5, 300);
thetaNL = zeros(size(lambda));
thetaNL(1) = theta0;
tol = 1e-12; maxIt = 50;
for i = 2:length(lambda)
    lam = lambda(i);
    x = thetaNL(i-1);
    for n = 1:maxIt
        R  = lam*sin(x) - x + theta0;
        dR = lam*cos(x) - 1;
        dx = -R/dR;
        x = x + dx;
        if abs(dx) < tol, break; end
    end
    thetaNL(i) = x;
end

%% Linearizzato
lambdaLIN = linspace(0, 0.95, 200);
thetaLIN = theta0./(1 - lambdaLIN);

fprintf(' lambda   theta_NL   theta_LIN\n');
for lam = [0.25 0.5 0.75 0.9]
    fprintf('%6.2f %10.4f %10.4f\n', lam, interp1(lambda, thetaNL, lam), theta0/(1 - lam));
end

figure;
plot(thetaNL, lambda, 'LineWidth', 1.5); hold on;
plot(thetaLIN, lambdaLIN, '--', 'LineWidth', 1.5);
yline(1, ':');
grid on; xlim([0 1.6]);
xlabel('\theta [rad]'); ylabel('\lambda = PL/K');
legend('non lineare', 'linearizzato', 'Location', 'southeast');
