# Patch test di Bonet in 3D con il Hex8 a deformazioni finite (versione Python di main_Patch_H8_NL.m)
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import leggi, Gauss, carichi_H8, vincoli_H8, forze_tangente_H8, tensioni_H8_NL, plot_deformata_H8, plot_residuo

elements, nodes, bc, loads, materials, kc = leggi('Patch_H8_NL')
nel = elements.shape[0]; nnod = nodes.shape[0]
bvol = np.zeros((nel, 3))

f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:4].ravel()
x_gl = X_gl.copy()

dlam = 0.1; nincr = 10; tol = 1e-10; maxit = 30
storia = []
print(' lam  iter   |R|/|F| alle iterazioni')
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
    print('%4.1f %5d  ' % (lam, k) + ''.join(' %.0e' % r for r in res))

# nodi interni e tensioni nei 216 punti di Gauss
x = x_gl.reshape(-1, 3); X = nodes[:, 1:4]
interni = np.setdiff1d(np.arange(nnod), bc[:, 0].astype(int) - 1)
print('nodi interni: max |x - (2X, 3Y/4, 3Z/4)| = %.1e' % np.abs(x[interni] - X[interni]*[2, 0.75, 0.75]).max())
s = []; Jg = []
for el in elements:
    ne = el[2:10].astype(int) - 1
    sg, jg = tensioni_H8_NL(materials[0, 1:3], gp, X[ne], x[ne]); s.append(sg); Jg.append(jg)
s = np.vstack(s); Jg = np.concatenate(Jg)
J = 2*0.75*0.75; mu = 100; la = 100                                    # soluzione esatta
print('J:   da %.6f a %.6f   (esatto %.6f)' % (Jg.min(), Jg.max(), J))
print('s11: da %.4f a %.4f   (esatto %.4f)' % (s[:, 0].min(), s[:, 0].max(), mu/J*(4 - 1) + la/J*np.log(J)))
print('s22: da %.4f a %.4f   (esatto %.4f)' % (s[:, 1].min(), s[:, 1].max(), mu/J*(9/16 - 1) + la/J*np.log(J)))
print('s33: da %.4f a %.4f   (esatto %.4f)' % (s[:, 2].min(), s[:, 2].max(), mu/J*(9/16 - 1) + la/J*np.log(J)))
print('max |s12|, |s13|, |s23| = %.1e' % np.abs(s[:, 3:]).max())

fig = plt.figure(figsize=(11, 4.5))
plot_deformata_H8(nodes, elements, x_gl - X_gl, 1, fig.add_subplot(1, 2, 1, projection='3d'))
plt.title('Patch test 3D: x = (2X, 3Y/4, 3Z/4)')
plot_residuo(storia, tol, fig.add_subplot(1, 2, 2))
plt.show()
