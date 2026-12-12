# Mensola 3D in Hex8 lineari: convergenza con la mesh e confronto con la trave (versione Python di main_Mensola_H8.m)
import time
import numpy as np
import matplotlib.pyplot as plt
from funzioni_H8 import Gauss, dati_Mensola_H8, carichi_H8, vincoli_H8, soluzione_lineare_H8, plot_deformata_H8

L = 10; b = 1; h = 1
E = 1e4; nu = 0.3; P = 1
gp, gw = Gauss(-1, 1, 2)

# trave: Eulero-Bernoulli + deformabilita' a taglio (Timoshenko, k = 5/6)
I = b*h**3/12; G = E/(2*(1 + nu)); A = b*h
v_EB = P*L**3/(3*E*I); v_T = v_EB + P*L/(5/6*G*A)
print('trave: Eulero-Bernoulli v = %.5f,  con il taglio v = %.5f\n' % (v_EB, v_T))

mesh = [(10, 1, 1), (20, 2, 2), (40, 4, 4), (80, 4, 4), (80, 8, 8)]
print(' mesh (nx x ny x nz)   gdl     v punta   v/v_trave   sum R_z   tempo [s]')
for nx, ny, nz in mesh:
    t0 = time.time()
    nodes, elements, bc, loads, kc, materials = dati_Mensola_H8(L, b, h, nx, ny, nz, E, nu, P)
    nel = elements.shape[0]; nnod = nodes.shape[0]
    bvol = np.zeros((nel, 3))
    f_gl = carichi_H8(loads, nnod)
    gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
    u, R, k_gl = soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw)
    punta = loads[:, 0].astype(int)
    v = -u[3*punta - 1].mean()                     # abbassamento (-u_z) medio della faccia di punta
    print('  %3d x %d x %d        %6d   %.5f    %.4f    %.4f    %.1f' % (nx, ny, nz, 3*nnod, v, v/v_T, R[2::3].sum(), time.time() - t0))

nodes, elements, bc, loads, kc, materials = dati_Mensola_H8(L, b, h, 40, 4, 4, E, nu, P)
nnod = nodes.shape[0]
u, R, k_gl = soluzione_lineare_H8(nodes, elements, materials, kc, np.zeros((elements.shape[0], 3)),
                                  carichi_H8(loads, nnod), *vincoli_H8(bc, nnod), gp, gw)
plt.figure(figsize=(8, 5))
plot_deformata_H8(nodes, elements, u, 5)
plt.title('Mensola 40 x 4 x 4, deformata lineare (amp = 5)')
plt.show()
