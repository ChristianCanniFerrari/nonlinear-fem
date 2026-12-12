# Colonna in torsione (Bonet, Gil, Wood, par. 10.12.5): colonna 1 x 1 x 6 con una trave 3 x 1 x 1 in sommita'
# 576 Hex8 di lato 0.25, base Z = 0 incastrata, pressione follower su meta' delle due facce laterali della trave
# (versione Python di Gen_File_Colonna_H8.m)
import numpy as np
from funzioni_H8 import mesh_H8, scrivi

E = 250                                         # modulo di Young
nu = 0.25                                       # coefficiente di Poisson (mu = lambda = 100)
p = 20                                          # pressione nominale (il 100 del testo non torna con le figure del libro)
tol = 1e-9                                      # tolleranza per riconoscere i nodi

# 1. mesh: griglia 12 x 4 x 28, poi solo colonna e trave
nodes, elements = mesh_H8(3, 1, 7, 12, 4, 28)                    # [0,3] x [0,1] x [0,7]
nodes[:, 1:3] -= [1.5, 0.5]                                      # X in [-1.5,1.5], Y in [-0.5,0.5]
conn = elements[:, 2:10].astype(int) - 1                         # connettivita' (da 0)
Xc = nodes[conn, 1:4].mean(axis=1)                               # baricentri degli elementi
tieni = (Xc[:, 2] > 6) | (np.abs(Xc[:, 0]) < 0.5)                # trave oppure colonna
conn = conn[tieni]                                               # 576 elementi
usati = np.unique(conn)                                          # nodi usati
nuovo = np.zeros(nodes.shape[0], int); nuovo[usati] = np.arange(len(usati))   # rinumerazione
nodes = np.c_[np.arange(1, len(usati) + 1), nodes[usati, 1:4]]   # 925 nodi
nel = conn.shape[0]
elements = np.c_[np.arange(1, nel + 1), np.ones(nel), nuovo[conn] + 1]

# 2. facce in pressione [ID, n1..n4, p], antiorarie viste dall'esterno
press = []
for e in elements[:, 2:10].astype(int):
    Xe = nodes[e - 1, 1:4]; c = Xe.mean(0)
    if c[2] > 6 and c[0] > 0 and np.all(np.abs(Xe[[2, 3, 6, 7], 1] - 0.5) < tol):
        press.append(list(e[[3, 7, 6, 2]]) + [p])               # faccia Y = +0.5
    elif c[2] > 6 and c[0] < 0 and np.all(np.abs(Xe[[0, 1, 4, 5], 1] + 0.5) < tol):
        press.append(list(e[[0, 1, 5, 4]]) + [p])               # faccia Y = -0.5
press = np.c_[np.arange(1, len(press) + 1), np.array(press)]

# 3. vincoli, carichi, molle, materiale
base = np.where(np.abs(nodes[:, 3]) < tol)[0] + 1                # nodi della base
bc = np.c_[base, np.ones((len(base), 3)), np.zeros((len(base), 3))]
scrivi('Colonna_H8', nodes=nodes, elements=elements, bc=bc, loads=[1, 0, 0, 0], kc=[1, 0, 0, 0],
       materials=[1, E, nu], press=press)
print('Colonna_H8: %d nodi, %d elementi, %d facce in pressione, %d nodi incastrati'
      % (nodes.shape[0], nel, press.shape[0], len(base)))
