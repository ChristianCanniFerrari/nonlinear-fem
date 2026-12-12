# Cilindro spesso (Mio_8) come strato di Hex8: locking volumetrico e mean dilatation
# (versione Python di main_Cilindro_H8_MD.m)
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from scipy.integrate import quad
from scipy.optimize import brentq
from funzioni_H8 import leggi, Gauss, carichi_H8, vincoli_H8, plot_campo_H8, plot_residuo
from funzioni_H8_MD import forze_tangente_H8_MD


def raggio_esatto(q, mu, A, B):
    """raggio interno attuale a del cilindro neo-Hookeano incomprimibile in deformazione piana
       con carico morto q: q A/a = mu * int_a^b (lam^2 - lam^-2)/r dr"""
    def eq(a):
        lam = lambda r: r/np.sqrt(r**2 - a**2 + A**2)
        b = np.sqrt(B**2 + a**2 - A**2)
        return mu*quad(lambda r: (lam(r)**2 - lam(r)**-2)/r, a, b)[0] - q*A/a
    return brentq(eq, A*(1 + 1e-9), 3*A)


# 1. Dati
elements, nodes, bc, loads, materials, kc = leggi('Cilindro_H8')
R_in, R_out, q = 5.0, 10.0, 0.8                   # come nel Gen_File
nel = elements.shape[0]; nnod = nodes.shape[0]
bvol = np.zeros((nel, 3))
gp, gw = Gauss(-1, 1, 2)
f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
X_gl = nodes[:, 1:4].ravel()
E = materials[0, 1]

X = nodes[:, 1:4]
nodi_in = np.where(np.abs(np.hypot(X[:, 0], X[:, 1]) - R_in) < 1e-6)[0]     # nodi sul raggio interno
e_r = X[nodi_in, 0:2]/R_in                                                    # versori radiali

# 2. Parte lineare: x = X, una sola soluzione K u = f, al variare di nu
nu_v = [0.3, 0.45, 0.49, 0.499, 0.4999, 0.49999]
tab = np.zeros((len(nu_v), 4))
print('\n LINEARE: u_r interno / Lame\n     nu      u_r Lame    standard   mean dil.')
for j, nu in enumerate(nu_v):
    materials[:, 2] = nu
    ur = np.zeros(2)
    for md in [0, 1]:
        _, k0, _, _ = forze_tangente_H8_MD(X_gl, nodes, elements, materials, kc, bvol, gp, gw, md)
        u = np.zeros(3*nnod)
        u[gdl_a] = spla.spsolve(k0[gdl_a][:, gdl_a], f_gl[gdl_a])
        U = u.reshape(-1, 3)
        ur[md] = np.mean(np.sum(U[nodi_in, 0:2]*e_r, axis=1))            # media di u . e_r
    A_ = q*R_in**2/(R_out**2 - R_in**2)                                    # Lame in deformazione piana
    B_ = q*R_in**2*R_out**2/(R_out**2 - R_in**2)
    ur_lame = (1 + nu)/E*((1 - 2*nu)*A_*R_in + B_/R_in)
    tab[j] = [nu, ur_lame, ur[0]/ur_lame, ur[1]/ur_lame]
    print(' %8.5f  %10.4e  %9.4f  %9.4f' % tuple(tab[j]))

# 3. Parte non lineare: nu = 0.4999, carico q in nincr incrementi
nu = 0.4999
materials[:, 2] = nu
mu = E/(2*(1 + nu))
nincr = 10; tol = 1e-8; maxit = 30
lam_v = np.arange(1, nincr + 1)/nincr
a = np.zeros((nincr + 1, 2)); a[0] = R_in        # raggio interno attuale: colonna 0 standard, 1 mean dilatation
x_fin = []; p_fin = []; storia_md = []

for md in [0, 1]:
    x_gl = X_gl.copy()
    for n, lam in enumerate(lam_v, start=1):
        res = []
        for k in range(maxit):
            t_gl, k_gl, fv_gl, p_el = forze_tangente_H8_MD(x_gl, nodes, elements, materials, kc, bvol, gp, gw, md)
            R = t_gl - lam*(f_gl + fv_gl)
            res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[lam*(f_gl[gdl_a] + fv_gl[gdl_a]), t_gl[gdl_v]]))
            if res[-1] < tol:
                break
            x_gl[gdl_a] -= spla.spsolve(k_gl[gdl_a][:, gdl_a], R[gdl_a])
        if md == 1:
            storia_md.append(res)
        x = x_gl.reshape(-1, 3)
        a[n, md] = np.mean(np.hypot(x[nodi_in, 0], x[nodi_in, 1]))
    x_fin.append(x_gl.copy()); p_fin.append(p_el)

a_es = np.r_[R_in, [raggio_esatto(lam*q, mu, R_in, R_out) for lam in lam_v]]
print('\n NON LINEARE (nu = %.4f): raggio interno a/A' % nu)
print('    q      standard   mean dil.   esatta')
for n in range(nincr + 1):
    print(' %5.2f   %9.4f   %9.4f   %7.4f' % (q*n/nincr, a[n, 0]/R_in, a[n, 1]/R_in, a_es[n]/R_in))

# 4. Grafici
plt.figure('Locking lineare', figsize=(6, 4))
plt.semilogx(0.5 - tab[:, 0], tab[:, 2], 'o-', lw=2, label='Hex8 standard')
plt.semilogx(0.5 - tab[:, 0], tab[:, 3], 's-', lw=2, label='Hex8 mean dilatation')
plt.axhline(1, color='k', ls='--', label='Lam\u00e9')
plt.gca().invert_xaxis(); plt.grid(True, which='both')
plt.xlabel('0.5 - nu'); plt.ylabel('u_r / u_r Lam\u00e9'); plt.legend(); plt.title('Cilindro lineare'); plt.tight_layout()

plt.show()

plt.figure('Curva di carico', figsize=(6, 4))
qq = q*np.r_[0, lam_v]
plt.plot(a[:, 0]/R_in, qq, 'o-', lw=2, label='Hex8 standard')
plt.plot(a[:, 1]/R_in, qq, 's-', lw=2, label='Hex8 mean dilatation')
plt.plot(a_es/R_in, qq, 'k--', lw=1.5, label='esatta incomprimibile')
plt.grid(True); plt.xlabel('a / A'); plt.ylabel('q'); plt.legend(); plt.title('Cilindro non lineare, nu = %.4f' % nu); plt.tight_layout()

plt.show()

fig = plt.figure('Pressione', figsize=(12, 5))
for md, tit in [(0, 'standard'), (1, 'mean dilatation')]:
    ax = plot_campo_H8(nodes, elements, x_fin[md] - X_gl, 1, p_fin[md], 'p', fig.add_subplot(1, 2, md + 1, projection='3d'))
    ax.view_init(elev=90, azim=-90); ax.set_title('%s: deformata (amp = 1) e pressione' % tit)

plt.show()

plt.figure('Residuo mean dilatation', figsize=(6, 4))
plot_residuo(storia_md, tol)
plt.show()
