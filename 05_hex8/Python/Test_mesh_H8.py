# Passo 0: controllo dei generatori di mesh Hex8 (versione Python di Test_mesh_H8.m)
import numpy as np
from funzioni_H8 import Gauss, mesh_H8, estrudi_Q4, controlla_mesh_H8

gp, gw = Gauss(-1, 1, 2)

# 1. Parallelepipedo 3 x 1 x 0.5 diviso in 6 x 2 x 2 elementi
Lx, Ly, Lz, nx, ny, nz = 3, 1, 0.5, 6, 2, 2
nodes, elements = mesh_H8(Lx, Ly, Lz, nx, ny, nz)
vol, detJ_min = controlla_mesh_H8(nodes, elements, gp, gw)
print('1. Parallelepipedo %g x %g x %g, mesh %d x %d x %d' % (Lx, Ly, Lz, nx, ny, nz))
print('   nodi %d (atteso %d), elementi %d (atteso %d)' % (nodes.shape[0], (nx + 1)*(ny + 1)*(nz + 1), elements.shape[0], nx*ny*nz))
print('   nodi dell\'elemento 1:', elements[0, 2:10].astype(int))
print('   loro coordinate:')
print(nodes[elements[0, 2:10].astype(int) - 1, 1:4])
print('   volume totale %.6f (atteso %.6f)' % (vol.sum(), Lx*Ly*Lz))
print('   det J minimo %.6e, atteso (hx*hy*hz)/8 = %.6e' % (detJ_min.min(), (Lx/nx)*(Ly/ny)*(Lz/nz)/8))

# 2. Strato estruso dalla mesh 2D del patch test (4 Quad4 distorti in [0,1]x[0,1])
nodes2 = np.array([[1, 0, 0], [2, 0.45, 0], [3, 1, 0], [4, 0, 0.55], [5, 0.4, 0.6],
                   [6, 1, 0.45], [7, 0, 1], [8, 0.6, 1], [9, 1, 1]])
elements2 = np.array([[1, 1, 1, 2, 5, 4], [2, 1, 2, 3, 6, 5], [3, 1, 4, 5, 8, 7], [4, 1, 5, 6, 9, 8]])
t = 0.2
nodes, elements = estrudi_Q4(nodes2, elements2, t)
vol, detJ_min = controlla_mesh_H8(nodes, elements, gp, gw)
print('\n2. Patch 2D estruso con spessore t = %g' % t)
print('   nodi %d, elementi %d' % (nodes.shape[0], elements.shape[0]))
print('   elemento 1:', elements[0].astype(int))
print('   volume totale %.6f (atteso area*t = %.6f)' % (vol.sum(), 1*t))
print('   det J minimo per elemento:', np.array2string(detJ_min, precision=5))

# 3. Che cosa succede con una numerazione sbagliata (faccia inferiore in senso orario)
elements_err = elements.copy()
elements_err[0, 2:10] = elements[0, [5, 4, 3, 2, 9, 8, 7, 6]]
vol, detJ_min = controlla_mesh_H8(nodes, elements_err, gp, gw)
print('\n3. Elemento 1 numerato in senso orario')
print('   volume dell\'elemento 1 %.6f, det J minimo %.6e  -> negativo: numerazione da correggere' % (vol[0], detJ_min[0]))
print('   elementi con det J <= 0:', np.where(detJ_min <= 0)[0] + 1)
