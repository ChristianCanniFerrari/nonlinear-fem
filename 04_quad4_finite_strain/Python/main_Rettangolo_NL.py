# Esercizio rettangolo Quad4 in flessione non lineare (Mio 13)
import numpy as np
import matplotlib.pyplot as plt
from funzioni_Q4_NL import (Gauss, leggi, carichi, vincoli, forze_tangente_Quad4,
                            plot_deformata_Q4, plot_J_Q4, plot_residuo)

## 1. Lettura dei dati
elements, nodes, bc, loads, materials, kc = leggi('Quad4_Rettangolo_NL')
nel = elements.shape[0]
nnod = nodes.shape[0]

bvol = np.zeros((nel, 2))
bvol[[3, 4], 0] = 1e3                           # elementi 4 e 5:  bx = 1e3
bvol[5:10, 1] = 100                             # elementi 6-10:   by = 100

## 2. Carichi nodali, vincoli, punti di Gauss
f_gl = carichi(loads, nnod)
gdl_a, gdl_v, u_v = vincoli(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:3].ravel()                    # configurazione iniziale
x_gl = X_gl.copy()                              # configurazione attuale

## 3. Newton-Raphson
dlam = 0.1                                      # incremento del carico
nincr = 10                                      # incrementi totali
tol = 1e-8                                      # tolleranza per Newton
maxit = 30                                      # numero massimo di iterazioni
nodo_c = 1070                                   # nodo da controllare

out = [[0, 0, 0]]
storia = []                                     # residui di ogni incremento, per il grafico
print('  lam   iter     ux1070     uy1070    |R|/|F|  alle iterazioni')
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
    storia.append(res)
    u = x_gl - X_gl
    out.append([lam, u[2*nodo_c - 2], u[2*nodo_c - 1]])
    print('%4.1f   %5d    %10.5f   %10.5f  ' % (lam, k, u[2*nodo_c - 2], u[2*nodo_c - 1]),
          ' '.join('%.0e' % r for r in res))
    if res[-1] >= tol:
        print(' Nessuna convergenza a lam = %.2f' % lam); break
out = np.array(out)

## 4. Spostamenti e reazioni vincolari
print('-'*64); print('  \t\t  ux  \t\t  uy  '); print('-'*64)
for i in range(nnod):
    print('  %d   %15.6e  %15.6e  ' % (i + 1, u[2*i], u[2*i + 1]))
print('-'*64); print('  \t\t  Rx  \t\t  Ry  '); print('-'*64)
for i in bc[:, 0].astype(int):
    print('  %d   %15.6e  %15.6e  ' % (i, R[2*i - 2], R[2*i - 1]))

## 5. Curva carico-spostamento, deformata, J e residuo
plt.figure(figsize=(5.2, 3.8))
plt.plot(out[:, 2], out[:, 0], 'o-', color='r', label='u_y nodo 1070')
plt.plot(out[:, 1], out[:, 0], 's--', color='g', label='u_x nodo 1070')
plt.grid(True); plt.xlabel('spostamento'); plt.ylabel('lambda'); plt.legend()
plt.show()
plt.figure(figsize=(7, 3.4))
plot_deformata_Q4(nodes, elements, u, 1)
plt.show()
plt.figure(figsize=(7, 3.4))
plot_J_Q4(nodes, elements, u)
plt.show()
plt.figure(figsize=(5.6, 3.8))
plot_residuo(storia, tol)
plt.show()
