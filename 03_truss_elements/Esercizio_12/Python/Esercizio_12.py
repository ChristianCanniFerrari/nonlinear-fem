# Esercizio 12 - Mensola a traliccio con carico trasversale (slide)
import numpy as np
import matplotlib.pyplot as plt
from funzioni_fem import leggi, carichi, vincoli, forze_tangente, plot_deformata

# %% 1. Lettura dei dati
nome = 'Mensola'
nodes, elements, bc, loads = leggi(nome)    # file in dati/Mensola
ndim = nodes.shape[1] - 1                   # dimensione del problema
nnod = nodes.shape[0]                       # numero di nodi

# %% 2. Carichi, vincoli, configurazione iniziale
f_gl = carichi(loads, ndim, nnod)           # P = lam*Pref, lam = PL^2/EI
gdl_a, gdl_v, u_v = vincoli(bc, ndim, nnod)  # gdl liberi/vincolati (da 0)
X_gl = nodes[:, 1:].ravel().copy()          # [x1, y1, x2, y2, ...]
x_gl = X_gl.copy()                          # configurazione attuale
x_gl[gdl_v] = X_gl[gdl_v] + u_v             # spostamenti imposti
Lt = nodes[:, 1].max() - nodes[:, 1].min()  # luce della mensola
dlam = 0.2                                  # incremento di lambda
lamfin = 10.0                               # lambda finale
tol = 1e-7                                  # tolleranza

# %% 3. Newton-Raphson a incrementi di carico
Kaa = lambda K: K[np.ix_(gdl_a, gdl_a)]
node_loaded = loads[:, 0].astype(int)
out = [(0.0, 0.0, 0.0)]                     # lam,  v/L,  u/L
print(' P*L^2/EI  iter     v/L      u/L   lineare   |R|/|F| alle iterazioni')
for i in range(1, int(round(lamfin/dlam)) + 1):
    lam = i*dlam                            # dlam, 2*dlam, ..., lamfin
    res = []                                # storia del residuo
    for k in range(1, 31):
        t_gl, k_gl = forze_tangente(x_gl, X_gl, elements, ndim)
        R = t_gl - lam*f_gl                 # residuo
        res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(lam*f_gl))
        if res[-1] < tol:                   # convergenza
            break
        x_gl[gdl_a] -= np.linalg.solve(Kaa(k_gl), R[gdl_a])  # passo di Newton
    u = x_gl - X_gl
    v = -u[ndim*node_loaded - 1].mean()     # abbassamento punta
    w = -u[ndim*node_loaded - 2].mean()     # verso l'incastro
    out.append((lam, v/Lt, w/Lt))
    if abs(lam - round(lam)) < tol or i == 1:
        print(f' {lam:7.1f} {k - 1:5d} {v/Lt:9.4f} {w/Lt:8.4f} {lam/3:8.4f}  '
              + ''.join(f' {r:.0e}' for r in res))
    if res[-1] >= tol:
        print(f' Nessuna convergenza a PL^2/EI = {lam:.1f}')
        break
out = np.array(out)

# %% 4. Curva carico-spostamento e deformata finale
plt.figure()
plt.plot(out[:, 1], out[:, 0], '-', lw=2, label='$v$ (trasversale)')
plt.plot(out[:, 2], out[:, 0], '--', lw=2, label='$u$ (assiale)')
plt.grid(True); plt.xlabel('spostamento della punta / $L$')
plt.ylabel('$PL^2/EI$')
plt.legend()
plt.show()
plt.figure()
plot_deformata(nodes, elements, x_gl - X_gl, 1)
plt.show()
