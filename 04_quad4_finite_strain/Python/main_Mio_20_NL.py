# Esercizio Mio_20 con il Quad4 a deformazioni finite
import numpy as np
import matplotlib.pyplot as plt
from funzioni_Q4_NL import Gauss, leggi, carichi, vincoli, forze_tangente_Quad4, plot_deformata_Q4

## 1. Lettura dei dati
elements, nodes, bc, loads, materials, kc = leggi('Mio_20_NL')
nel = elements.shape[0]
nnod = nodes.shape[0]

## 2. Forze di volume per elemento (come nel main lineare)
bvol = np.zeros((nel, 2))
bvol[[4, 6], 0] = 20                            # elementi 5 e 7: bx = 20
bvol[5, 1] = -20                                # elemento 6:     by = -20

## 3. Carichi nodali, vincoli, punti di Gauss
f_gl = carichi(loads, nnod)
gdl_a, gdl_v, u_v = vincoli(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:3].ravel()                    # configurazione iniziale [x1 y1 x2 y2 ...]
x_gl = X_gl.copy()                              # configurazione attuale

## 4. Newton-Raphson a incrementi di carico
dlam = 0.1
nincr = 10
tol = 1e-8
maxit = 30
nodo_c = 16                                     # nodo di controllo

out = [[0, 0, 0]]                               # lam, ux, uy del nodo di controllo
print(' lam  iter      ux16       uy16    |R|/|F| alle iterazioni')
for n in range(1, nincr + 1):
    lam = n*dlam
    x_gl[gdl_v] = X_gl[gdl_v] + lam*u_v         # spostamenti imposti dell'incremento
    res = []
    for k in range(maxit):
        t_gl, k_gl, fv_gl = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw)
        R = t_gl - lam*(f_gl + fv_gl)                                           # residuo
        res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[lam*(f_gl + fv_gl)[gdl_a], t_gl[gdl_v]]))
        if res[-1] < tol:
            break
        x_gl[gdl_a] -= np.linalg.solve(k_gl[np.ix_(gdl_a, gdl_a)], R[gdl_a])  # passo di Newton
    u = x_gl - X_gl
    out.append([lam, u[2*nodo_c - 2], u[2*nodo_c - 1]])
    print('%4.1f %5d %10.5f %10.5f  ' % (lam, k, u[2*nodo_c - 2], u[2*nodo_c - 1]),
          ' '.join('%.0e' % r for r in res))
    if res[-1] >= tol:
        print(' Nessuna convergenza a lam = %.2f' % lam); break
out = np.array(out)

## 5. Spostamenti e reazioni finali (come nel main lineare)
print('-'*64); print('  \t\t  ux  \t\t   uy  '); print('-'*64)
for i in range(nnod):
    print('  %4d   %15.6e  %15.6e ' % (i + 1, u[2*i], u[2*i + 1]))
print('-'*64); print('  \t\t  Rx  \t\t   Ry  '); print('-'*64)
for i in bc[:, 0].astype(int):
    print('  %4d   %15.6e  %15.6e ' % (i, R[2*i - 2], R[2*i - 1]))

## 6. Curva carico-spostamento e deformata
plt.figure(figsize=(5.2, 3.8))
plt.plot(out[:, 2], out[:, 0], 'o-', label='u_y nodo 16')
plt.plot(out[:, 1], out[:, 0], 's--', label='u_x nodo 16')
plt.grid(True); plt.xlabel('spostamento'); plt.ylabel('lambda'); plt.legend()
plt.show()
plt.figure(figsize=(6, 4))
plot_deformata_Q4(nodes, elements, u, 1)
plt.show()
