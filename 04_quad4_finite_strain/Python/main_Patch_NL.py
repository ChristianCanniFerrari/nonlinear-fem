# Patch test di Bonet con il Quad4 a deformazioni finite
import numpy as np
import matplotlib.pyplot as plt
from funzioni_Q4_NL import (Gauss, leggi, carichi, vincoli, forze_tangente_Quad4,
                            tensioni_Quad4_NL, plot_deformata_Q4)

## 1. Lettura dei dati
elements, nodes, bc, loads, materials, kc = leggi('Patch_NL')
nel = elements.shape[0]
nnod = nodes.shape[0]
bvol = np.zeros((nel, 2))                       # nessuna forza di volume

## 2. Carichi, vincoli, punti di Gauss
f_gl = carichi(loads, nnod)
gdl_a, gdl_v, u_v = vincoli(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:3].ravel()
x_gl = X_gl.copy()

## 3. Newton-Raphson
dlam = 0.1
nincr = 10
tol = 1e-10
maxit = 30

print(' lam  iter   |R|/|F| alle iterazioni')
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
    print('%4.1f %5d  ' % (lam, k), ' '.join('%.0e' % r for r in res))

## 4. Nodo interno e tensioni nei 16 punti di Gauss
x = x_gl.reshape(-1, 2)
print('nodo 5: x = (%.6f, %.6f),  atteso (2X, 3Y/4) = (%.6f, %.6f)'
      % (x[4, 0], x[4, 1], 2*nodes[4, 1], 0.75*nodes[4, 2]))
s = np.vstack([tensioni_Quad4_NL(materials[int(el[1]) - 1, 1:3], gp, nodes[el[2:6].astype(int) - 1, 1:3],
                                 x[el[2:6].astype(int) - 1]) for el in elements])
J = 1.5; mu = 100; la = 100                     # soluzione esatta
print('sxx: da %.4f a %.4f   (esatto: %.4f)' % (s[:, 0].min(), s[:, 0].max(), mu/J*(4 - 1) + la/J*np.log(J)))
print('syy: da %.4f a %.4f   (esatto: %.4f)' % (s[:, 1].min(), s[:, 1].max(), mu/J*(9/16 - 1) + la/J*np.log(J)))
print('max |sxy| = %.1e' % np.abs(s[:, 2]).max())

plt.figure(figsize=(5.5, 3.2))
plot_deformata_Q4(nodes, elements, x_gl - X_gl, 1)
plt.show()
