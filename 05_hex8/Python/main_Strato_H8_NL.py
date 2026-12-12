# Strato di Hex8 estruso dal Mio_20 contro il tuo Quad4 a deformazioni finite (versione Python di main_Strato_H8_NL.m)
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import (leggi, Gauss, carichi_H8, vincoli_H8, forze_tangente_H8, forze_tangente_Quad4,
                         tensioni_H8_NL, plot_campo_H8, plot_residuo)

gp, gw = Gauss(-1, 1, 2)
dlam = 0.1; nincr = 10; tol = 1e-8; maxit = 30

# 1. Quad4 a deformazioni finite (il tuo main_Mio_20_NL)
elements2, nodes2, bc2, loads2, materials2, kc2 = leggi('Mio_20_NL')
nnod2 = nodes2.shape[0]
bvol2 = np.zeros((elements2.shape[0], 2)); bvol2[[4, 6], 0] = 20; bvol2[5, 1] = -20
f2 = np.zeros(2*nnod2)
for r in loads2:
    f2[2*int(r[0]) - 2:2*int(r[0])] += r[1:3]
gdl_v2 = np.array([2*int(r[0]) - 2 + c for r in bc2 for c in range(2) if r[1 + c] == 1])
u_v2 = np.array([r[3 + c] for r in bc2 for c in range(2) if r[1 + c] == 1])
gdl_a2 = np.setdiff1d(np.arange(2*nnod2), gdl_v2)
X2 = nodes2[:, 1:3].ravel(); x2 = X2.copy()

# 2. Hex8 a deformazioni finite sullo strato estruso
elements, nodes, bc, loads, materials, kc = leggi('Strato_Mio_20_H8')
nel = elements.shape[0]; nnod = nodes.shape[0]
bvol = np.zeros((nel, 3)); bvol[[4, 6], 0] = 20; bvol[5, 1] = -20
f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
X_gl = nodes[:, 1:4].ravel(); x_gl = X_gl.copy()

storia = []
print(' lam   it Q4  it H8   ux16 Q4    ux16 H8    uy16 Q4    uy16 H8    max|u_H8 - u_Q4|')
for n in range(1, nincr + 1):
    lam = n*dlam
    # Quad4
    x2[gdl_v2] = X2[gdl_v2] + lam*u_v2
    for k2 in range(maxit):
        t2, kk2, fv2 = forze_tangente_Quad4(x2, nodes2, elements2, materials2, kc2, bvol2, gp, gw)
        R2 = t2 - lam*(f2 + fv2)
        if np.linalg.norm(R2[gdl_a2])/np.linalg.norm(np.r_[lam*(f2[gdl_a2] + fv2[gdl_a2]), t2[gdl_v2]]) < tol:
            break
        x2[gdl_a2] -= np.linalg.solve(kk2[np.ix_(gdl_a2, gdl_a2)], R2[gdl_a2])
    # Hex8
    x_gl[gdl_v] = X_gl[gdl_v] + lam*u_v
    res = []
    for k in range(maxit):
        t_gl, k_gl, fv_gl = forze_tangente_H8(x_gl, nodes, elements, materials, kc, bvol, gp, gw)
        R = t_gl - lam*(f_gl + fv_gl)
        res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[lam*(f_gl[gdl_a] + fv_gl[gdl_a]), t_gl[gdl_v]]))
        if res[-1] < tol:
            break
        x_gl[gdl_a] -= spla.spsolve(k_gl[gdl_a][:, gdl_a], R[gdl_a])
    storia.append(res)
    u2 = (x2 - X2).reshape(-1, 2); U = (x_gl - X_gl).reshape(-1, 3)
    scarto = max(np.abs(U[:nnod2, :2] - u2).max(), np.abs(U[nnod2:, :2] - u2).max())
    print('%4.1f %5d %6d  %9.5f  %9.5f  %9.5f  %9.5f   %.1e' % (lam, k2, k, u2[15, 0], U[15, 0], u2[15, 1], U[15, 1], scarto))
print('max |u_z| = %.1e' % np.abs(U[:, 2]).max())

# J negli elementi alla fine
x = x_gl.reshape(-1, 3)
J_el = np.array([tensioni_H8_NL(materials[0, 1:3], gp, nodes[el[2:10].astype(int) - 1, 1:4], x[el[2:10].astype(int) - 1])[1].mean()
                 for el in elements])
fig = plt.figure(figsize=(11, 4.5))
ax = plot_campo_H8(nodes, elements, x_gl - X_gl, 1, J_el, 'J', fig.add_subplot(1, 2, 1, projection='3d'))
ax.view_init(elev=70, azim=-90); plt.title('Strato Mio_20, deformata non lineare (amp = 1) e J')
plot_residuo(storia, tol, fig.add_subplot(1, 2, 2))
plt.show()
