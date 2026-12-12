# Esercizio 8 - Colonna imperfetta: soluzione non lineare e soluzione linearizzata
import numpy as np
import matplotlib.pyplot as plt

theta0 = 0.08
# Linearizzazione (sin(theta) ~ theta):  lambda*theta - theta + theta0 = 0
#   => theta_LIN = theta0/(1 - lambda), definita solo per lambda < 1

# Non lineare: controllo di forza con Newton (anche oltre lambda = 1)
lambda_ = np.linspace(0.0, 1.5, 300)
theta_NL = np.zeros_like(lambda_)
theta_NL[0] = theta0
tol, max_it = 1e-12, 50
for i in range(1, len(lambda_)):
    lam = lambda_[i]
    x = theta_NL[i - 1]
    for _ in range(max_it):
        R = lam*np.sin(x) - x + theta0
        dR = lam*np.cos(x) - 1
        dx = -R/dR
        x += dx
        if abs(dx) < tol:
            break
    theta_NL[i] = x

# Linearizzato
lambda_LIN = np.linspace(0.0, 0.95, 200)
theta_LIN = theta0/(1.0 - lambda_LIN)

print(' lambda   theta_NL   theta_LIN')
for lam in [0.25, 0.5, 0.75, 0.9]:
    print('%6.2f %10.4f %10.4f' % (lam, np.interp(lam, lambda_, theta_NL), theta0/(1 - lam)))

plt.plot(theta_NL, lambda_, label='non lineare')
plt.plot(theta_LIN, lambda_LIN, '--', label='linearizzato')
plt.axhline(1.0, ls=':', color='k', lw=0.8)
plt.grid(True); plt.xlim(0, 1.6)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$\lambda = PL/K$')
plt.legend(loc='lower right')
plt.show()
