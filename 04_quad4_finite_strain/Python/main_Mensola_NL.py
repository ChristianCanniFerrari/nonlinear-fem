# Mensola di Quad4 con carico in punta: grandi spostamenti (come l'esercizio 12 del traliccio)
import numpy as np
import matplotlib.pyplot as plt
from funzioni_Q4_NL import Gauss, leggi, carichi, vincoli, forze_tangente_Quad4, plot_deformata_Q4

## 1. Lettura dei dati
elements, nodes, bc, loads, materials, kc = leggi('Mensola_NL')
nel = elements.shape[0]
nnod = nodes.shape[0]
bvol = np.zeros((nel, 2))

## 2. Carichi, vincoli, punti di Gauss
f_gl = carichi(loads, nnod)                     # P = lam*EI/L^2,  lam = P*L^2/EI
gdl_a, gdl_v, u_v = vincoli(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:3].ravel()
x_gl = X_gl.copy()
Lt = nodes[:, 1].max() - nodes[:, 1].min()      # luce della mensola
punta = loads[:, 0].astype(int)                 # nodi della sezione di punta

## 3. Newton-Raphson
dlam = 0.2
nincr = 50
tol = 1e-7
maxit = 30

out = [[0, 0, 0]]                               # lam, v/L, u/L
print(' P*L^2/EI  iter     v/L      u/L   |R|/|F| alle iterazioni')
for n in range(1, nincr + 1):
    lam = n*dlam
    x_gl[gdl_v] = X_gl[gdl_v] + lam*u_v
    res = []
    for k in range(maxit):
        t_gl, k_gl, fv_gl = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw)
        R = t_gl - lam*(f_gl + fv_gl)
        res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[lam*(f_gl + fv_gl)[gdl_a], t_gl[gdl_v]]))
        if res[-1] < tol:
            break
        x_gl[gdl_a] -= np.linalg.solve(k_gl[np.ix_(gdl_a, gdl_a)], R[gdl_a])
    u = x_gl - X_gl
    v = -u[2*punta - 1].mean()                  # abbassamento della punta
    w = -u[2*punta - 2].mean()                  # spostamento verso l'incastro
    out.append([lam, v/Lt, w/Lt])
    if n % 5 == 0 or n == 1:
        print(' %7.1f %5d %9.4f %8.4f  ' % (lam, k, v/Lt, w/Lt), ' '.join('%.0e' % r for r in res))
    if res[-1] >= tol:
        print(' Nessuna convergenza a PL^2/EI = %.1f' % lam); break
out = np.array(out)

## 4. Confronto con l'elastica e con il traliccio (esercizio 12)
rif = np.array([[1, 0.3017, 0.0564, 0.3025], [2, 0.4935, 0.1606, 0.4949],
                [5, 0.7138, 0.3876, 0.7165], [10, 0.8106, 0.5550, 0.8146]])
print('\n lam   v/L Quad4  v/L elastica  v/L traliccio   u/L Quad4  u/L elastica')
for r in rif:
    i = np.argmin(abs(out[:, 0] - r[0]))
    print('%4d  %9.4f  %11.4f  %13.4f  %10.4f  %11.4f' % (r[0], out[i, 1], r[1], r[3], out[i, 2], r[2]))

plt.figure(figsize=(5.6, 4.0))
plt.plot(out[:, 1], out[:, 0], '-', out[:, 2], out[:, 0], '--')
plt.plot(rif[:, 1], rif[:, 0], 'ko', rif[:, 2], rif[:, 0], 'ks', mfc='none')
plt.grid(True); plt.xlabel('spostamento della punta / L'); plt.ylabel('PL^2/EI')
plt.legend(['v Quad4', 'u Quad4', 'v elastica', 'u elastica'], loc='lower right')
plt.show()
plt.figure(figsize=(6.5, 4.4))
plot_deformata_Q4(nodes, elements, x_gl - X_gl, 1)
plt.show()
