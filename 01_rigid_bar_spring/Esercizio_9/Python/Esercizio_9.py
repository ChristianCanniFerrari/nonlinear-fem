# Esercizio 9 - Colonna perfetta: soluzione non lineare e soluzione linearizzata
import numpy as np
import matplotlib.pyplot as plt

theta = np.linspace(1e-4, 2.8, 500)

# Non lineare: rami non banali lambda = theta/sin(theta)
lambda_NL = theta/np.sin(theta)

# Linearizzazione (sin(theta) ~ theta): (lambda - 1)*theta = 0
#   => theta = 0 per ogni lambda, oppure lambda = 1 per ogni theta
plt.plot(theta, lambda_NL, label=r'non lineare, $\theta > 0$')
plt.plot(-theta, lambda_NL, label=r'non lineare, $\theta < 0$')
plt.plot([-theta[-1], theta[-1]], [1, 1], '--', label=r'linearizzato: $\lambda = 1$')
plt.plot([0, 0], [0, 4], 'k:', label=r'ramo fondamentale $\theta = 0$')
plt.plot(theta, 1 + theta**2/6, 'k-.', lw=1, label=r'$1 + \theta^2/6$')   # sviluppo vicino a theta = 0
plt.grid(True); plt.ylim(0, 4)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$\lambda = PL/K$')
plt.legend(loc='upper center')
plt.show()
