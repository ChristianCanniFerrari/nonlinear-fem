# Patch test 3D: cubo unitario 3 x 3 x 3 Hex8, nodi interni spostati (elementi distorti),
# sul contorno spostamenti lineari (MacNeal-Harder):  eps_x = eps_y = eps_z = gamma = 1e-3
import numpy as np
from funzioni_H8 import mesh_H8, scrivi

E = 1e6
nu = 0.25

nodes, elements = mesh_H8(1, 1, 1, 3, 3, 3)
X = nodes[:, 1:4]
interni = np.where(np.all((X > 1e-9) & (X < 1 - 1e-9), axis=1))[0]     # 8 nodi interni
n = nodes[interni, 0]
nodes[interni, 1:4] += 0.08*np.c_[np.cos(3*n), np.sin(5*n), np.cos(7*n)]

bordo = np.setdiff1d(np.arange(nodes.shape[0]), interni)
Xb = nodes[bordo, 1:4]
u_b = 1e-3*np.c_[(2*Xb[:, 0] + Xb[:, 1] + Xb[:, 2])/2,
                 (Xb[:, 0] + 2*Xb[:, 1] + Xb[:, 2])/2,
                 (Xb[:, 0] + Xb[:, 1] + 2*Xb[:, 2])/2]
bc = np.c_[nodes[bordo, 0], np.ones((len(bordo), 3)), u_b]

loads = np.array([[1, 0, 0, 0]])           # nessun carico
kc = np.array([[1, 0, 0, 0]])              # nessuna molla
materials = np.array([[1, E, nu]])

scrivi('Patch_H8', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
