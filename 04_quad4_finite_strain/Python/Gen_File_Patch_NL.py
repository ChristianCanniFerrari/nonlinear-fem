# Dati del patch test (Bonet 10.12.1): quadrato unitario con 4 Quad4 irregolari, x = 2X, y = 3Y/4 sul bordo
import numpy as np
from funzioni_Q4_NL import scrivi

E = 250
nu = 0.25

nodes = np.array([[1, 0, 0], [2, 0.45, 0], [3, 1, 0],
                  [4, 0, 0.55], [5, 0.4, 0.6], [6, 1, 0.45],
                  [7, 0, 1], [8, 0.6, 1], [9, 1, 1]])
elements = np.array([[1, 1, 1, 2, 5, 4], [2, 1, 2, 3, 6, 5],
                     [3, 1, 4, 5, 8, 7], [4, 1, 5, 6, 9, 8]])
bordo = np.array([1, 2, 3, 4, 6, 7, 8, 9])         # tutti i nodi tranne il 5
X = nodes[bordo - 1, 1:3]
bc = np.c_[bordo, np.ones(8), np.ones(8), X[:, 0], -0.25*X[:, 1]]   # u = (X, -Y/4)
loads = np.array([[5, 0, 0]])                       # nessun carico
kc = np.array([[5, 0, 0]])                          # nessuna molla
materials = np.array([[1, E, nu]])

scrivi('Patch_NL', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
