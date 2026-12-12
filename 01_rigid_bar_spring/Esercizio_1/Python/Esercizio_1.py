# Esercizio 1 - Mensola con molla: relazione di equilibrio nel piano (theta, q)
import numpy as np
import matplotlib.pyplot as plt

# Equilibrio nella configurazione deformata: F*L*cos(theta) = K*theta
# Forma adimensionale (q = F*L/K):  R(theta, q) = q*cos(theta) - theta = 0

# 1) Curva di livello R = 0: si traccia la relazione senza risolverla
T, Q = np.meshgrid(np.linspace(-np.pi/2, np.pi/2, 400), np.linspace(-12, 12, 400))
R = Q*np.cos(T) - T

fig, ax = plt.subplots(1, 2)
ax[0].contour(T, Q, R, levels=[0])
ax[0].grid(True)
ax[0].set_xlabel(r'$\theta$ [rad]'); ax[0].set_ylabel(r'$q = FL/K$')
ax[0].set_title(r'$R(\theta, q) = 0$ per $-\pi/2 < \theta < \pi/2$')

# 2) Forma esplicita q = theta/cos(theta) su un intervallo troppo ampio
theta = np.linspace(0.0, 2*np.pi, 2000)
q = theta/np.cos(theta)

ax[1].plot(theta, q)
ax[1].axvline(np.pi/2, ls=':'); ax[1].axvline(3*np.pi/2, ls=':')   # asintoti: cos(theta) = 0
ax[1].grid(True); ax[1].set_ylim(-30, 30)
ax[1].set_xlabel(r'$\theta$ [rad]'); ax[1].set_ylabel(r'$q = FL/K$')
ax[1].set_title(r'$q = \theta/\cos\theta$ per $0 < \theta < 2\pi$')
plt.show()
