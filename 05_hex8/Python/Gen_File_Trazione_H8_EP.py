# Trazione uniassiale elastoplastica: cubo unitario 3 x 3 x 3 Hex8 con i nodi interni spostati (mesh distorta)
# vincoli di simmetria su X = 0, Y = 0, Z = 0; spostamento u_x imposto sulla faccia X = 1; le altre facce libere
import numpy as np
from funzioni_H8 import mesh_H8, scrivi

E = 1000                                        # modulo di Young
nu = 0.3                                        # coefficiente di Poisson
ty0 = 20                                        # tensione di snervamento iniziale
H = 50                                          # modulo di incrudimento
tol = 1e-9                                      # tolleranza per riconoscere i nodi

# 1. mesh: cubo unitario 3 x 3 x 3, nodi interni spostati come nel Patch_H8_NL
nodes, elements = mesh_H8(1, 1, 1, 3, 3, 3)                              # mesh regolare
X = nodes[:, 1:4]                                                        # coordinate dei nodi
interni = np.where(np.all((X > tol) & (X < 1 - tol), axis=1))[0]         # nodi interni
n = nodes[interni, 0]                                                    # loro numeri
nodes[interni, 1:4] += 0.08*np.c_[np.cos(3*n), np.sin(5*n), np.cos(7*n)]   # distorsione

# 2. vincoli: [n, fx, fy, fz, ux, uy, uz]
nnod = nodes.shape[0]                                                    # numero di nodi
X = nodes[:, 1:4]                                                        # coordinate (distorte)
bc = np.c_[np.arange(1, nnod + 1), np.zeros((nnod, 6))]                  # una riga per nodo, tutto libero
bc[np.abs(X[:, 0]) < tol, 1] = 1                                         # u_x = 0 su X = 0 (simmetria)
bc[np.abs(X[:, 1]) < tol, 2] = 1                                         # u_y = 0 su Y = 0 (simmetria)
bc[np.abs(X[:, 2]) < tol, 3] = 1                                         # u_z = 0 su Z = 0 (simmetria)
dx = np.abs(X[:, 0] - 1) < tol                                           # nodi della faccia X = 1
bc[dx, 1] = 1                                                            # u_x imposto su X = 1 ...
bc[dx, 4] = 1                                                            # ... di valore 1: il main lo scala con il carico
bc = bc[np.any(bc[:, 1:4] == 1, axis=1)]                                 # tiene solo i nodi vincolati

# 3. carichi, molle, materiale
loads = np.array([[1, 0, 0, 0]])                                         # nessun carico: il problema e' in spostamento
kc = np.array([[1, 0, 0, 0]])                                            # nessuna molla
materials = np.array([[1, E, nu, ty0, H]])                               # [ID, E, nu, ty0, H]

scrivi('Trazione_H8_EP', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
print('Trazione_H8_EP: %d nodi, %d elementi, %d nodi vincolati' % (nnod, elements.shape[0], bc.shape[0]))
