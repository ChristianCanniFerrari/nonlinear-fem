# Trave in flessione pura come strato di Hex8 (versione Python di Gen_File_Trave_H8.m)
import numpy as np
import matplotlib.pyplot as plt
from funzioni_H8 import estrudi_Q4, scrivi

# 1. Parametri geometrici e controllo mesh
Lx = 20
Ly = 10
L_mesh = 1          # 10 per la mesh grossolana (2 elementi), piu' piccolo per raffinare
nx = round(Lx/L_mesh)
ny = round(Ly/L_mesh)

# 2. Generazione nodi (griglia strutturata)
x_vec = np.linspace(0, Lx, nx + 1)
y_vec = np.linspace(0, Ly, ny + 1)
X, Y = np.meshgrid(x_vec, y_vec)
nodes_coords = np.c_[X.ravel(order='F'), Y.ravel(order='F')]     # come [X(:), Y(:)] in MATLAB
nnod = nodes_coords.shape[0]
nodes = np.c_[np.arange(1, nnod + 1), nodes_coords]               # [ID_Nodo, X, Y]

# 3. Generazione elementi Quad4 (antiorari)
nel = nx*ny
connet = np.zeros((nel, 4), dtype=int)
el_id = 0
for c in range(1, nx + 1):
    for r in range(1, ny + 1):
        n1 = r + (c - 1)*(ny + 1)        # in basso a sinistra
        n2 = r + c*(ny + 1)              # in basso a destra
        n3 = r + 1 + c*(ny + 1)          # in alto a destra
        n4 = r + 1 + (c - 1)*(ny + 1)    # in alto a sinistra
        connet[el_id] = [n1, n2, n3, n4]
        el_id += 1
elements = np.c_[np.arange(1, nel + 1), np.ones(nel), connet]    # [ID_El, ID_Mat, N1 ... N4]

# 4. Plot della mesh 2D
plt.figure('Mesh Quad4', figsize=(8, 4))
for e in connet:
    p = nodes_coords[np.r_[e, e[0]] - 1]
    plt.plot(p[:, 0], p[:, 1], 'k-', lw=0.8)
plt.plot(nodes_coords[:, 0], nodes_coords[:, 1], 'ro', ms=3)
plt.axis('equal'); plt.grid(True)
plt.title('Mesh: %d nodi, %d elementi Quad4 (L_mesh = %g)' % (nnod, nel, L_mesh)); plt.xlabel('x'); plt.ylabel('y')
plt.show()

# 3.1 Strato di Hex8
nodes2 = nodes
elements2 = elements
nnod2 = nodes2.shape[0]          # numero di nodi nel 2D
t = 1                            # spessore di estrusione in z
nodes, elements = estrudi_Q4(nodes2, elements2, t)
nnod = nodes.shape[0]            # numero di nodi dopo l'estrusione

# loads: carico lineare q(y) sul bordo destro
q_star = 10
tol = 1e-5
nodi_dx_idx = np.where(np.abs(nodes_coords[:, 0] - Lx) < tol)[0]
sort_idx = np.argsort(nodes_coords[nodi_dx_idx, 1])
y_dx = nodes_coords[nodi_dx_idx, 1][sort_idx]
nodi_dx = nodi_dx_idx[sort_idx] + 1                             # numerazione da 1, come in MATLAB
Fx = np.zeros(len(nodi_dx))
Fy = np.zeros(len(nodi_dx))
q_fun = lambda y: q_star*((y - Ly/2)/(Ly/2))
for i in range(len(nodi_dx) - 1):
    y1 = y_dx[i]
    y2 = y_dx[i + 1]
    Lel = y2 - y1
    q1 = q_fun(y1)
    q2 = q_fun(y2)
    f1 = (Lel/6)*(2*q1 + q2)
    f2 = (Lel/6)*(q1 + 2*q2)
    Fx[i] += f1
    Fx[i + 1] += f2
nl = len(nodi_dx)               # numero di nodi a destra
loads = np.r_[np.c_[nodi_dx, t*Fx/2, t*Fy/2, np.zeros(nl)],
              np.c_[nodi_dx + nnod2, t*Fx/2, t*Fy/2, np.zeros(nl)]]

# materials
E = 1000
nu = 0.3
materials = np.array([[1, E, nu]])

# bc: u_z = 0 ovunque, u_x = 0 su X = 0, u_y = 0 nell'origine
bc = np.c_[np.arange(1, nnod + 1), np.zeros((nnod, 2)), np.ones(nnod), np.zeros((nnod, 3))]
bc[np.abs(nodes[:, 1]) < tol, 1] = 1
origine = (np.abs(nodes[:, 1]) < tol) & (np.abs(nodes[:, 2]) < tol)
bc[origine, 2] = 1

# kc
kc = np.array([[1, 0, 0, 0]])

scrivi('Flessione_Hex8', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
