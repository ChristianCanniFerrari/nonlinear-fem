# Trave in flessione H8 - analisi della convergenza, Hex8 standard e mean dilatation (lineare)
# (versione Python di main_Convergenza_Flessione_H8.m)
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import Gauss, carichi_H8, vincoli_H8
from funzioni_H8_MD import forze_tangente_H8_MD, dati_Flessione_H8

# 1. dati del problema (come nel Gen_File_Trave_H8)
Lx, Ly, t, q, E = 20.0, 10.0, 1.0, 10.0, 1000.0
c = Ly/2                                         # distanza dell'asse neutro dal bordo inferiore
L_v = [2, 1, 0.5, 0.25]                          # lati degli elementi: ogni volta la mesh si dimezza
nu_v = [0.3, 0.4999]                             # comprimibile e quasi incomprimibile
gp, gw = Gauss(-1, 1, 2)
rap = np.zeros((len(L_v), 2, 2))                 # rapporti numerico/esatto: (mesh, nu, elemento)
nel_v = np.zeros(len(L_v), dtype=int)

# 2. ciclo sulle mesh
for i, L_mesh in enumerate(L_v):
    nodes, elements, bc, loads, kc, materials = dati_Flessione_H8(Lx, Ly, L_mesh, t, q, E, nu_v[0])
    nel = elements.shape[0]; nnod = nodes.shape[0]; nel_v[i] = nel
    bvol = np.zeros((nel, 3))
    f_gl = carichi_H8(loads, nnod)
    gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
    X_gl = nodes[:, 1:4].ravel()
    nodi_dx = np.where(np.abs(nodes[:, 1] - Lx) < 1e-6)[0]
    for j, nu in enumerate(nu_v):
        materials[:, 2] = nu
        Ep = E/(1 - nu**2); nup = nu/(1 - nu)
        uy_es = -q/(2*c*Ep)*(Lx**2 + nup*(nodes[nodi_dx, 2] - c)**2) + q*nup*c/(2*Ep)   # u_y esatto
        for md in [0, 1]:
            _, k0, _, _ = forze_tangente_H8_MD(X_gl, nodes, elements, materials, kc, bvol, gp, gw, md)
            u = np.zeros(3*nnod)
            u[gdl_a] = spla.spsolve(k0[gdl_a][:, gdl_a], f_gl[gdl_a])
            U = u.reshape(-1, 3)
            rap[i, j, md] = U[nodi_dx, 1].mean()/uy_es.mean()
err = np.abs(rap - 1)

# 3. tabelle
print('\n RAPPORTO u_y numerico / esatto (bordo destro)')
print(' L_mesh   nel    nu=%.4f std  nu=%.4f md   nu=%.4f std  nu=%.4f md' % (nu_v[0], nu_v[0], nu_v[1], nu_v[1]))
for i in range(len(L_v)):
    print(' %6.3f  %5d   %10.4f   %10.4f    %10.4f   %10.4f' % (L_v[i], nel_v[i], rap[i, 0, 0], rap[i, 0, 1], rap[i, 1, 0], rap[i, 1, 1]))
print('\n ORDINE DI CONVERGENZA  p = log2(err(h)/err(h/2))')
print('    da -> a        nu=%.4f std  nu=%.4f md   nu=%.4f std  nu=%.4f md' % (nu_v[0], nu_v[0], nu_v[1], nu_v[1]))
for i in range(len(L_v) - 1):
    p = np.log2(err[i]/err[i + 1])
    print(' %5.3f -> %5.3f   %10.2f   %10.2f    %10.2f   %10.2f' % (L_v[i], L_v[i + 1], p[0, 0], p[0, 1], p[1, 0], p[1, 1]))

# 4. grafico di convergenza
L = np.array(L_v)
plt.figure('Convergenza', figsize=(6.5, 4.5))
plt.loglog(L, err[:, 0, 0], 'o-', lw=2, label='standard, nu = %.1f' % nu_v[0])
plt.loglog(L, err[:, 0, 1], 's-', lw=2, label='mean dil., nu = %.1f' % nu_v[0])
plt.loglog(L, err[:, 1, 0], 'o--', lw=2, label='standard, nu = %.4f' % nu_v[1])
plt.loglog(L, err[:, 1, 1], 's--', lw=2, label='mean dil., nu = %.4f' % nu_v[1])
plt.loglog(L, err[-1, 0, 1]*(L/L[-1])**2, 'k:', lw=1.5, label='pendenza 2')
plt.grid(True, which='both'); plt.xlabel('L_mesh'); plt.ylabel('|u_y / u_y esatto - 1|')
plt.legend(loc='center left'); plt.title('Trave in flessione: convergenza della freccia'); plt.tight_layout()
plt.show()
