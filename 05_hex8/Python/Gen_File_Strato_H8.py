# Strato di Hex8 (spessore t = 1) estruso dal tuo esercizio Mio_20 (Quad4), con u_z = 0 ovunque:
# deve dare la stessa soluzione del Quad4 in deformazione piana
import numpy as np
from funzioni_H8 import leggi, estrudi_Q4, scrivi

elements2, nodes2, bc2, loads2, materials, kc2 = leggi('Mio_20_NL')
nnod2 = nodes2.shape[0]
t = 1

nodes, elements = estrudi_Q4(nodes2, elements2, t)
nnod = nodes.shape[0]

# vincoli: u_z = 0 in tutti i nodi; i vincoli del 2D su entrambe le copie del nodo
bc = np.c_[np.arange(1, nnod + 1), np.zeros((nnod, 2)), np.ones(nnod), np.zeros((nnod, 3))]
for r in bc2:
    for m in [int(r[0]), int(r[0]) + nnod2]:
        bc[m - 1, 1:3] = r[1:3]          # fx, fy
        bc[m - 1, 4:6] = r[3:5]          # ux, uy imposti (cedimento del nodo 1)

# carichi e molle: meta' su ciascuna copia del nodo
loads = np.r_[np.c_[loads2[:, 0], loads2[:, 1:3]/2, np.zeros(len(loads2))],
              np.c_[loads2[:, 0] + nnod2, loads2[:, 1:3]/2, np.zeros(len(loads2))]]
kc = np.r_[np.c_[kc2[:, 0], kc2[:, 1:3]/2, np.zeros(len(kc2))],
           np.c_[kc2[:, 0] + nnod2, kc2[:, 1:3]/2, np.zeros(len(kc2))]]

scrivi('Strato_Mio_20_H8', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
