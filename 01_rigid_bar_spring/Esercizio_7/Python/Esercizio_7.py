# Esercizio 7 - Colonna con molla, sistema imperfetto: controllo di spostamento e di forza
import numpy as np
import matplotlib.pyplot as plt

theta0 = 0.08                              # difetto iniziale [rad]
# Equilibrio: P*L*sin(theta) = K*(theta - theta0)
# Residuo:    R(theta; lambda) = lambda*sin(theta) - theta + theta0

# Controllo di spostamento: si assegna theta, lambda e' esplicito
theta = np.linspace(theta0, 2.5, 500)
lambda_CS = (theta - theta0)/np.sin(theta)

# Controllo di forza: si assegna lambda, theta con Newton-Raphson
lambda_CF = np.linspace(0.0, 2.5, 220)
theta_CF = np.zeros_like(lambda_CF)
theta_CF[0] = theta0                       # a carico nullo theta = theta0
tol, max_it = 1e-12, 60
for i in range(1, len(lambda_CF)):
    lam = lambda_CF[i]
    x = theta_CF[i - 1]                    # punto di partenza: soluzione precedente
    for _ in range(max_it):
        R = lam*np.sin(x) - x + theta0
        dR = lam*np.cos(x) - 1.0
        dx = -R/dR
        x += dx
        if abs(dx) < tol:
            break
    theta_CF[i] = x

plt.plot(theta, lambda_CS, label='controllo di spostamento')
plt.plot(theta_CF, lambda_CF, 'o', ms=4, mfc='none', label='controllo di forza (Newton)')
plt.grid(True)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$\lambda = PL/K$')
plt.legend(loc='upper left')
plt.show()

# Sensibilita' al difetto: theta0 sempre piu' piccolo
for th0 in [0.15, 0.08, 0.03]:
    th = np.linspace(th0, 2.5, 500)
    plt.plot(th, (th - th0)/np.sin(th), label=r'$\theta_0 = %.2f$' % th0)
th = np.linspace(1e-3, 2.5, 500)
plt.plot(th, th/np.sin(th), 'k--', label=r'perfetto ($\theta_0 = 0$)')
plt.axhline(1.0, ls=':', color='k', lw=0.8)
plt.grid(True)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$\lambda = PL/K$')
plt.legend(loc='upper left')
plt.show()
