# Mensola 3D in Hex8 a deformazioni finite: grandi spostamenti contro l'elastica (versione Python di main_Mensola_H8_NL.m)
import time
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import (Gauss, dati_Mensola_H8, carichi_H8, vincoli_H8, forze_tangente_H8,
                         tensioni_H8_NL, plot_campo_H8, plot_residuo)

L = 10; b = 1; h = 1; E = 1e4; nu = 0.3
nx, ny, nz = 40, 1, 4
EI = E*b*h**3/12
P_rif = EI/L**2                                    # lam = P L^2/EI

nodes, elements, bc, loads, kc, materials = dati_Mensola_H8(L, b, h, nx, ny, nz, E, nu, P_rif)
nel = elements.shape[0]; nnod = nodes.shape[0]
bvol = np.zeros((nel, 3))
f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:4].ravel(); x_gl = X_gl.copy()
punta = loads[:, 0].astype(int)

dlam = 0.5; nincr = 20; tol = 1e-8; maxit = 30
out = np.zeros((nincr + 1, 3)); storia = []
t0 = time.time()
print('mesh %d x %d x %d, %d gdl' % (nx, ny, nz, 3*nnod))
print(' PL^2/EI  iter    v/L      u/L    |R|/|F| alle iterazioni')
for n in range(1, nincr + 1):
    lam = n*dlam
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
    u = x_gl - X_gl
    v = -u[3*punta - 1].mean(); w = -u[3*punta - 3].mean()       # abbassamento e rientro della punta
    out[n] = [lam, v/L, w/L]
    if n % 2 == 0 or n == 1:
        print(' %6.1f %5d %9.4f %8.4f  ' % (lam, k, v/L, w/L) + ''.join(' %.0e' % r for r in res))
    if res[-1] >= tol:
        print(' Nessuna convergenza a PL^2/EI = %.1f' % lam); break
print('tempo %.0f s' % (time.time() - t0))

# confronto con l'elastica (esercizio 12)
rif = np.array([[1, 0.3017, 0.0564], [2, 0.4935, 0.1606], [5, 0.7138, 0.3876], [10, 0.8106, 0.5550]])
print('\n lam   v/L Hex8  v/L elastica   u/L Hex8  u/L elastica')
for r in rif:
    i = np.argmin(np.abs(out[:, 0] - r[0]))
    print('%4d  %9.4f  %11.4f  %9.4f  %11.4f' % (r[0], out[i, 1], r[1], out[i, 2], r[2]))

# tensioni e J alla fine: von Mises e J per elemento (media sui punti di Gauss)
x = x_gl.reshape(-1, 3)
s_vm = np.zeros(nel); J_el = np.zeros(nel)
for i, el in enumerate(elements):
    ne = el[2:10].astype(int) - 1
    s, Jg = tensioni_H8_NL(materials[0, 1:3], gp, nodes[ne, 1:4], x[ne])
    p = s[:, :3].mean(1)                                           # pressione p = tr(sigma)/3
    dev = s[:, :3] - p[:, None]                                    # parte deviatorica
    vm = np.sqrt(1.5*((dev**2).sum(1) + 2*(s[:, 3:]**2).sum(1)))   # sqrt(3/2 s:s)
    s_vm[i] = vm.mean(); J_el[i] = Jg.mean()
print('\nJ: min %.3f  max %.3f      von Mises max %.1f' % (J_el.min(), J_el.max(), s_vm.max()))

fig = plt.figure(figsize=(14, 4.5))
ax1 = fig.add_subplot(1, 3, 1)
ax1.plot(out[:, 1], out[:, 0], '-', out[:, 2], out[:, 0], '--', lw=1.5)
ax1.plot(rif[:, 1], rif[:, 0], 'ko', rif[:, 2], rif[:, 0], 'ks'); ax1.grid(True)
ax1.set_xlabel('spostamento della punta / L'); ax1.set_ylabel('PL^2/EI')
ax1.legend(['v Hex8', 'u Hex8', 'v elastica', 'u elastica'], loc='lower right')
ax2 = plot_campo_H8(nodes, elements, x_gl - X_gl, 1, s_vm, 'von Mises', fig.add_subplot(1, 3, 2, projection='3d'))
ax2.view_init(elev=10, azim=-90); ax2.set_title('PL^2/EI = 10, tensione di von Mises')
plot_residuo(storia, tol, fig.add_subplot(1, 3, 3))
plt.tight_layout(); plt.show()
