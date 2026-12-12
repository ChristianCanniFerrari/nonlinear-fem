# Esercizio 3 - Mensola con molla: controllo di forza con Newton-Raphson
import numpy as np
import matplotlib.pyplot as plt

theta_max = 1.45
q_max = theta_max/np.cos(theta_max)
q_N = np.linspace(0.0, q_max, 80)          # carichi assegnati
theta_N = np.zeros_like(q_N)               # rotazioni calcolate (theta = 0 per q = 0)
n_it = np.zeros(len(q_N), dtype=int)       # iterazioni di Newton per ogni carico
tol, max_it = 1e-12, 50

for i in range(1, len(q_N)):
    q = q_N[i]
    x = theta_N[i - 1]                     # punto di partenza: soluzione al carico precedente
    for n in range(1, max_it + 1):
        R = q*np.cos(x) - x                # residuo
        dR = -q*np.sin(x) - 1              # derivata del residuo
        dx = -R/dR
        x += dx
        if abs(dx) < tol:
            break
    theta_N[i] = x
    n_it[i] = n
print('iterazioni di Newton per carico: massimo %d, media %.1f' % (n_it.max(), n_it[1:].mean()))

# Confronto con la curva di livello R = 0 (Es. 1) e con il controllo di spostamento (Es. 2)
theta = np.linspace(0.0, theta_max, 300)
T, Q = np.meshgrid(theta, np.linspace(0.0, q_max, 300))

plt.contour(T, Q, Q*np.cos(T) - T, levels=[0], linewidths=4, colors='0.8')
plt.plot([], [], lw=4, color='0.8', label='curva $R=0$ (Es. 1)')
plt.plot(theta, theta/np.cos(theta), '--', label='controllo di spostamento (Es. 2)')
plt.plot(theta_N, q_N, 'o', ms=4, mfc='none', label='controllo di forza, Newton')
plt.grid(True)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$q = FL/K$')
plt.legend(loc='upper left')
plt.show()
