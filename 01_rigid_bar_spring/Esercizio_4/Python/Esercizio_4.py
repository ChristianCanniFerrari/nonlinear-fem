# Esercizio 4 - Mensola con molla: modello linearizzato ed errore relativo
import numpy as np
import matplotlib.pyplot as plt

theta = np.linspace(0.0, 1.45, 400)
q_NL = theta/np.cos(theta)                 # non lineare
q_LIN = theta                              # linearizzato (cos(theta) ~ 1)

# errore relativo sul carico: (F_NL - F_L)/F_L = 1/cos(theta) - 1
err = (1/np.cos(theta) - 1)*100
err_lim = 5                                # errore limite [%]
theta_lim = np.arccos(1/(1 + err_lim/100))
print('errore del %d%%: theta = %.4f rad = %.2f gradi' % (err_lim, theta_lim, np.degrees(theta_lim)))

fig, ax = plt.subplots(1, 2)
ax[0].plot(theta, q_NL, label='non lineare')
ax[0].plot(theta, q_LIN, '--', label='linearizzato')
ax[0].grid(True); ax[0].legend(loc='upper left')
ax[0].set_xlabel(r'$\theta$ [rad]'); ax[0].set_ylabel(r'$q = FL/K$')

ax[1].plot(theta, err, label='esatto')
ax[1].plot(theta, 50*theta**2, ':', label=r'stima $50\theta^2$')     # stima per piccole rotazioni
ax[1].axhline(err_lim, ls=':', color='k', lw=0.8)
ax[1].plot(theta_lim, err_lim, 'o')
ax[1].grid(True); ax[1].set_xlim(0, 1.4); ax[1].set_ylim(0, 60); ax[1].legend(loc='upper left')
ax[1].set_xlabel(r'$\theta$ [rad]'); ax[1].set_ylabel('errore relativo su F [%]')
plt.show()
