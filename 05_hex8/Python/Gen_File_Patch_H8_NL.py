# Patch test di Bonet in 3D: stessa mesh distorta del Patch_H8, sul contorno x = (2X, 3Y/4, 3Z/4)
import numpy as np
from funzioni_H8 import mesh_H8, scrivi

E = 250
nu = 0.25                                    # mu = lambda = 100

nodes, elements = mesh_H8(1, 1, 1, 3, 3, 3)
X = nodes[:, 1:4]
interni = np.where(np.all((X > 1e-9) & (X < 1 - 1e-9), axis=1))[0]
n = nodes[interni, 0]
nodes[interni, 1:4] += 0.08*np.c_[np.cos(3*n), np.sin(5*n), np.cos(7*n)]

bordo = np.setdiff1d(np.arange(nodes.shape[0]), interni)
Xb = nodes[bordo, 1:4]
bc = np.c_[nodes[bordo, 0], np.ones((len(bordo), 3)), Xb[:, 0], -0.25*Xb[:, 1], -0.25*Xb[:, 2]]    # u = (X, -Y/4, -Z/4)

loads = np.array([[1, 0, 0, 0]])
kc = np.array([[1, 0, 0, 0]])
materials = np.array([[1, E, nu]])

scrivi('Patch_H8_NL', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
