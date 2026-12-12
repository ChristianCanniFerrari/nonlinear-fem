# Esercizio 2 - Mensola con molla: controllo di spostamento
import numpy as np
import matplotlib.pyplot as plt

# Si assegna la rotazione theta e si calcola il carico che la produce:
# q = F*L/K = theta/cos(theta)
theta = np.linspace(0.0, 1.45, 250)        # rotazioni assegnate (theta < pi/2)
q = theta/np.cos(theta)

plt.plot(theta, q)
plt.axvline(np.pi/2, ls=':')               # asintoto: asta verticale
plt.grid(True)
plt.xlabel(r'$\theta$ [rad]'); plt.ylabel(r'$q = FL/K$')
plt.title('Controllo di spostamento')
plt.show()
