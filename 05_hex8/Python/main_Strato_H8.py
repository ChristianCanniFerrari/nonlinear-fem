# Strato di Hex8 estruso dal Mio_20 contro il tuo Quad4 lineare (versione Python di main_Strato_H8.m)
import numpy as np
import matplotlib.pyplot as plt
from funzioni_H8 import leggi, Gauss, carichi_H8, vincoli_H8, soluzione_lineare_H8, soluzione_lineare_Q4, plot_deformata_H8

gp, gw = Gauss(-1, 1, 2)

# 1. Quad4 lineare (deformazione piana), dati del Mio_20 con le forze di volume del main
elements2, nodes2, bc2, loads2, materials2, kc2 = leggi('Mio_20_NL')
bvol2 = np.zeros((elements2.shape[0], 2)); bvol2[[4, 6], 0] = 20; bvol2[5, 1] = -20
u2 = soluzione_lineare_Q4(nodes2, elements2, materials2, kc2, bvol2, loads2, bc2, gp, gw)

# 2. Hex8 lineare sullo strato estruso
elements, nodes, bc, loads, materials, kc = leggi('Strato_Mio_20_H8')
nel = elements.shape[0]; nnod = nodes.shape[0]; nnod2 = nodes2.shape[0]
bvol = np.zeros((nel, 3)); bvol[[4, 6], 0] = 20; bvol[5, 1] = -20

f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
u, R, k_gl = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw)

U = u.reshape(-1, 3)
U0, U1 = U[:nnod2], U[nnod2:]                       # faccia Z = 0 e faccia Z = t
U2 = u2.reshape(-1, 2)
print('max |u_H8(Z=0) - u_Q4|         = %.2e' % np.abs(U0[:, :2] - U2).max())
print('max |u_H8(Z=t) - u_H8(Z=0)|    = %.2e' % np.abs(U1 - U0).max())
print('max |u_z|                      = %.2e' % np.abs(U[:, 2]).max())
print('nodo 16:  Quad4 (%.6f, %.6f)   Hex8 nodo 16 (%.6f, %.6f)   Hex8 nodo %d (%.6f, %.6f)'
      % (U2[15, 0], U2[15, 1], U0[15, 0], U0[15, 1], 16 + nnod2, U1[15, 0], U1[15, 1]))


plt.figure(figsize=(7, 5))
ax = plot_deformata_H8(nodes, elements, u, 0.1)
ax.view_init(elev=70, azim=-90)
plt.title('Strato Mio_20 in Hex8, deformata lineare (amp = 0.1)')
plt.show()
