# Dati dell'esercizio Mio 13: rettangolo 5L x 2L, mesh 50 x 20, carico a farfalla sul lato destro
import numpy as np
from funzioni_Q4_NL import scrivi

L = 1.0
L_tot = 5*L                                         # base del dominio
H_tot = 2*L                                         # altezza del dominio
nx = 50                                             # elementi lungo la base
ny = 20                                             # elementi lungo l'altezza
E = 20e3
nu = 0.3

x_vec = np.linspace(0, L_tot, nx + 1)
y_vec = np.linspace(0, H_tot, ny + 1)
X, Y = np.meshgrid(x_vec, y_vec)                    # prima varia X, poi Y
nodes_coords = np.c_[X.ravel(), Y.ravel()]
nnod = nodes_coords.shape[0]
nodes = np.c_[np.arange(1, nnod + 1), nodes_coords]

elements = []
for j in range(1, ny + 1):
    for i in range(1, nx + 1):
        n1 = i + (j - 1)*(nx + 1)                   # in basso a sinistra, poi in senso antiorario
        elements.append([len(elements) + 1, 1, n1, n1 + 1, n1 + 1 + (nx + 1), n1 + (nx + 1)])
elements = np.array(elements)

tol = 1e-5
q_star = 1e2
kc = 1e3

nodi_dx = np.where(abs(nodes[:, 1] - L_tot) < tol)[0]
nodi_dx = nodi_dx[np.argsort(nodes_coords[nodi_dx, 1])]
y_dx = nodes_coords[nodi_dx, 1]
Fx = np.zeros(len(nodi_dx)); Fy = np.zeros(len(nodi_dx))
q_fun = lambda y: q_star*((y - H_tot/2)/(H_tot/2))  # carico a farfalla, da -q* a +q*
for i in range(len(nodi_dx) - 1):
    y1, y2 = y_dx[i], y_dx[i + 1]
    Leq = y2 - y1
    q1, q2 = q_fun(y1), q_fun(y2)
    Fx[i] += Leq/6*(2*q1 + q2)                      # forze nodali equivalenti del carico lineare
    Fx[i + 1] += Leq/6*(q1 + 2*q2)
loads = np.c_[nodi_dx + 1, Fx, Fy]

origin_node = np.where((abs(nodes[:, 1]) < tol) & (abs(nodes[:, 2]) < tol))[0] + 1
nodi_sx = np.setdiff1d(np.where(abs(nodes[:, 1]) < tol)[0] + 1, origin_node)
bc = np.r_[np.c_[origin_node, np.ones(1), np.ones(1), np.zeros(1), np.zeros(1)],
           np.c_[nodi_sx, np.ones(len(nodi_sx)), np.zeros(len(nodi_sx)), np.zeros(len(nodi_sx)), np.zeros(len(nodi_sx))]]
nodi_kc = np.array([[2, 0, kc], [3, 0, kc]])
materials = np.array([[1, E, nu]])

scrivi('Quad4_Rettangolo_NL', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=nodi_kc, materials=materials)
