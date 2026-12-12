# Esercizio 5 - Colonna con molla, sistema perfetto: diagramma di biforcazione
import numpy as np
import matplotlib.pyplot as plt

# Equilibrio: P*L*sin(theta) = K*theta,  lambda = P*L/K
# Ramo banale:     theta = 0 per ogni lambda
# Rami non banali: lambda = theta/sin(theta)   (theta != 0)
theta = np.linspace(1e-3, 3.0, 800)        # si parte da 1e-3 per evitare la forma 0/0
lam = theta/np.sin(theta)

plt.plot(theta, lam, label=r'ramo $\theta > 0$')
plt.plot(-theta, lam, label=r'ramo $\theta < 0$')
plt.plot([0, 0], [0, 1], 'k-', label='ramo banale stabile')
plt.plot([0, 0], [1, 5], 'k:', label='ramo banale instabile')
plt.plot(0, 1, 'ko', label='biforcazione')
plt.grid(True); plt.ylim(0, 5)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$\lambda = PL/K$')
plt.legend(loc='upper center')
plt.show()
