# Cilindro spesso dell'esercizio Mio_8 (quarto di corona, raggi 5 e 10) come strato di Hex8 (spessore t = 1, u_z = 0):
# deformazione piana, pressione interna q per unita' di area iniziale (carico morto)
# (versione Python di Gen_File_Cilindro_H8.m)
import numpy as np
from funzioni_H8 import estrudi_Q4, scrivi

R_in = 5.0
R_out = 10.0
nr = 8                  # suddivisioni nello spessore
nt = 30                 # suddivisioni lungo l'arco
t = 1.0                 # spessore dello strato
q = 0.8                 # pressione interna
E = 3.0                 # con nu -> 0.5 si ha mu = E/(2(1 + nu)) = 1
nu = 0.4999
tol = 1e-5

# 1. mesh di Quad4 (come in Gen_File_Mio_8)
r_vec = np.linspace(R_in, R_out, nr + 1)
th_vec = np.linspace(0, np.pi/2, nt + 1)
R, TH = np.meshgrid(r_vec, th_vec)
XY = np.c_[(R*np.cos(TH)).ravel(order='F'), (R*np.sin(TH)).ravel(order='F')]    # come X(:) in MATLAB
nnod2 = XY.shape[0]
nodes2 = np.c_[np.arange(1, nnod2 + 1), XY]
elements2 = []
for i in range(1, nr + 1):
    for j in range(1, nt + 1):
        n1 = j + (i - 1)*(nt + 1)          # (R_min, Theta_min)
        n2 = j + i*(nt + 1)                # (R_max, Theta_min)
        n3 = j + 1 + i*(nt + 1)            # (R_max, Theta_max)
        n4 = j + 1 + (i - 1)*(nt + 1)      # (R_min, Theta_max)
        elements2.append([len(elements2) + 1, 1, n1, n2, n3, n4])
elements2 = np.array(elements2)

# 2. strato di Hex8
nodes, elements = estrudi_Q4(nodes2, elements2, t)
nnod = nodes.shape[0]

# 3. carichi: pressione q sul raggio interno, forze nodali come in Gen_File_Mio_8, meta' per ciascuna faccia Z = 0, Z = t
dist = np.hypot(XY[:, 0], XY[:, 1])
nodi_in = np.where(np.abs(dist - R_in) < tol)[0]
ang = np.arctan2(XY[nodi_in, 1], XY[nodi_in, 0])
ordine = np.argsort(ang); nodi_in = nodi_in[ordine]; ang = ang[ordine]
F2 = np.zeros((len(nodi_in), 2))
for i in range(len(nodi_in) - 1):
    Feq = q*R_in*(ang[i + 1] - ang[i])/2*t          # meta' della forza dell'arco a ciascun nodo
    F2[i] += Feq*np.array([np.cos(ang[i]), np.sin(ang[i])])
    F2[i + 1] += Feq*np.array([np.cos(ang[i + 1]), np.sin(ang[i + 1])])
loads = np.r_[np.c_[nodi_in + 1, F2/2, np.zeros(len(nodi_in))],
              np.c_[nodi_in + 1 + nnod2, F2/2, np.zeros(len(nodi_in))]]

# 4. vincoli: u_z = 0 ovunque, simmetria u_y = 0 su Y = 0 e u_x = 0 su X = 0
X = nodes[:, 1:4]
bc = np.c_[np.arange(1, nnod + 1), np.zeros((nnod, 2)), np.ones(nnod), np.zeros((nnod, 3))]
bc[np.abs(X[:, 0]) < tol, 1] = 1        # fx
bc[np.abs(X[:, 1]) < tol, 2] = 1        # fy

kc = np.array([[1, 0, 0, 0]])           # nessuna molla
materials = np.array([[1, E, nu]])

scrivi('Cilindro_H8', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
print('Cilindro_H8: %d nodi, %d elementi, %d nodi caricati' % (nnod, elements.shape[0], loads.shape[0]))
