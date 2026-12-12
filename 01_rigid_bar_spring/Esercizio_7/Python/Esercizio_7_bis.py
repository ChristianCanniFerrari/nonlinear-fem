# Esercizio 7 (bis) - Colonna imperfetta: i due rami e il confronto con il sistema perfetto
import numpy as np
import matplotlib.pyplot as plt

theta0 = 0.05

# Controllo di spostamento: ramo theta > theta0 e ramo theta < 0
theta_pos = np.linspace(theta0, 2.7, 600)
lambda_pos = (theta_pos - theta0)/np.sin(theta_pos)
theta_neg = np.linspace(-2.7, -1e-3, 800)
lambda_neg = (theta_neg - theta0)/np.sin(theta_neg)

# Controllo di forza (Newton) a partire da theta0
lambda_CF = np.linspace(0.0, 5.0, 100)
theta_CF = np.zeros_like(lambda_CF)
theta_CF[0] = theta0
tol, max_it = 1e-12, 60
for i in range(1, len(lambda_CF)):
    lam = lambda_CF[i]
    x = theta_CF[i - 1]
    for _ in range(max_it):
        R = lam*np.sin(x) - x + theta0
        dR = lam*np.cos(x) - 1.0
        dx = -R/dR
        x += dx
        if abs(dx) < tol:
            break
    theta_CF[i] = x

# Sistema perfetto: rami non banali e ramo banale
theta_P = np.linspace(1e-3, 2.7, 600)
lambda_P = theta_P/np.sin(theta_P)

grigio = '0.8'
plt.plot(theta_P, lambda_P, color=grigio, lw=6, label='perfetto')
plt.plot(-theta_P, lambda_P, color=grigio, lw=6)
plt.plot([0, 0], [0, 5], color=grigio, lw=6)
plt.plot(theta_pos, lambda_pos, 'b', lw=2, label=r'controllo di spostamento ($\theta_0 = 0.05$)')
plt.plot(theta_neg, lambda_neg, 'b', lw=2)
plt.plot(theta_CF, lambda_CF, 'ro', ms=4, label='controllo di forza (Newton)')
plt.grid(True); plt.xlim(-3, 3); plt.ylim(0, 5)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$\lambda = PL/K$')
plt.legend(loc='upper center')
plt.show()
