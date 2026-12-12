# Patch test 3D del Hex8 lineare (versione Python di main_Patch_H8.m)
import numpy as np
import matplotlib.pyplot as plt
from funzioni_H8 import (leggi, Gauss, carichi_H8, vincoli_H8, soluzione_lineare_H8, tensioni_H8,
                         controlla_mesh_H8, plot_deformata_H8)

elements, nodes, bc, loads, materials, kc = leggi('Patch_H8')
nel = elements.shape[0]; nnod = nodes.shape[0]
bvol = np.zeros((nel, 3))

f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
gp, gw = Gauss(-1, 1, 2)

vol, detJ_min = controlla_mesh_H8(nodes, elements, gp, gw)
print('mesh: %d elementi, %d nodi, volume %.6f, det J minimo %.3e' % (nel, nnod, vol.sum(), detJ_min.min()))

u, R, k_gl = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw)

# 1. spostamenti dei nodi interni contro il campo esatto
X = nodes[:, 1:4]
u_es = 1e-3*np.c_[(2*X[:, 0] + X[:, 1] + X[:, 2])/2, (X[:, 0] + 2*X[:, 1] + X[:, 2])/2, (X[:, 0] + X[:, 1] + 2*X[:, 2])/2].ravel()
print('max |u - u_esatto| nei nodi liberi: %.2e   (u ~ 1e-3)' % np.abs(u[gdl_a] - u_es[gdl_a]).max())

# 2. tensioni in tutti i punti di Gauss
sig = np.vstack([tensioni_H8(materials[0, 1:3], gp, nodes[el[2:10].astype(int) - 1, 1:4],
                             u[np.array([[3*n - 3, 3*n - 2, 3*n - 1] for n in el[2:10].astype(int)]).ravel()])
                 for el in elements])
print('tensioni in %d punti di Gauss:' % sig.shape[0])
for c, nome, es in zip(range(6), ['s11', 's22', 's33', 's12', 's13', 's23'], [2000, 2000, 2000, 400, 400, 400]):
    print('   %s  min %.6f  max %.6f   (esatto %g)' % (nome, sig[:, c].min(), sig[:, c].max(), es))

plt.figure(figsize=(6, 5))
plot_deformata_H8(nodes, elements, u, 100)
plt.title('Patch test 3D, deformata (amp = 100)')
plt.show()
