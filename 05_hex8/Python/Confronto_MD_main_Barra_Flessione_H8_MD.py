# Barra in flessione H8 - studio del volumetric locking (versione Python di Confronto_MD_main_Barra_Flessione_H8_MD.m)
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import leggi, Gauss, carichi_H8, vincoli_H8, plot_campo_H8, plot_residuo
from funzioni_H8_MD import forze_tangente_H8_MD

# Caricamento file
elements, nodes, bc, loads, materials, kc = leggi('Flessione_Hex8')

# Parametri del problema
X_min = nodes[:, 1].min(); X_max = nodes[:, 1].max(); L_tot = X_max - X_min     # lunghezza della trave
Y_min = nodes[:, 2].min(); Y_max = nodes[:, 2].max(); H = Y_max - Y_min         # altezza della trave
c = H/2                                     # asse neutro
q = 10                                      # carico (come q_star nel Gen_File)
nel = elements.shape[0]; nnod = nodes.shape[0]
bvol = np.zeros((nel, 3))

# Chiamata alle funzioni
gp, gw = Gauss(-1, 1, 2)
f_gl = carichi_H8(loads, nnod)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)
X_gl = nodes[:, 1:4].ravel()
nodi_dx = np.where(np.abs(nodes[:, 1] - X_max) < 1e-6)[0]                     # nodi sul bordo destro
E = materials[0, 1]

# Ciclo su vari coefficienti di Poisson
nu_v = [0.3, 0.45, 0.49, 0.499, 0.4999, 0.49999]
tab = np.zeros((len(nu_v), 4))
print('\n  LINEARE: u_y medio bordo dx / soluzione esatta \n    nu    soluzione esatta    standard     mean dil. ')
for j, nu in enumerate(nu_v):
    materials[:, 2] = nu
    uy = np.zeros(2)
    for md in [0, 1]:
        _, k0, _, _ = forze_tangente_H8_MD(X_gl, nodes, elements, materials, kc, bvol, gp, gw, md)   # rigidezza lineare
        u = np.zeros(3*nnod)
        u[gdl_a] = spla.spsolve(k0[gdl_a][:, gdl_a], f_gl[gdl_a])
        U = u.reshape(-1, 3)
        uy[md] = U[nodi_dx, 1].mean()                                       # freccia media sul bordo destro
    Ep = E/(1 - nu**2)                                                      # modulo in deformazione piana
    nup = nu/(1 - nu)                                                       # Poisson in deformazione piana
    uy_es = -q/(2*c*Ep)*(L_tot**2 + nup*(nodes[nodi_dx, 2] - c)**2) + q*nup*c/(2*Ep)   # soluzione lineare esatta
    tab[j] = [nu, uy_es.mean(), uy[0]/uy_es.mean(), uy[1]/uy_es.mean()]
    print(' %8.5f  %10.4e  %9.4f  %9.4f' % tuple(tab[j]))

# Parte non lineare: nu = 0.4999
nu = 0.4999
materials[:, 2] = nu
nincr = 10; tol = 1e-8; maxit = 30
lam_max = 10                                   # moltiplicatore di carico per vedere la non linearita'
lam_v = np.arange(1, nincr + 1)/nincr*lam_max
uy_nl = np.zeros((nincr + 1, 2))               # freccia media del bordo dx: colonna 0 standard, 1 mean dilatation
ux_nl = np.zeros((nincr + 1, 2))               # spostamento orizzontale medio del bordo dx
x_fin = [None, None]; p_fin = [None, None]
storia_md = []
nomi = ['STANDARD', 'MEAN DILATATION']
for md in [0, 1]:
    x_gl = X_gl.copy()
    print('\n %s (nu = %.4f)\n   lam      q    iter    uy medio    |R|/|F| alle iterazioni' % (nomi[md], nu))
    for n in range(nincr):
        lam = lam_v[n]
        res = []
        for k in range(maxit):
            t_gl, k_gl, fv_gl, p_el = forze_tangente_H8_MD(x_gl, nodes, elements, materials, kc, bvol, gp, gw, md)
            R = t_gl - lam*(f_gl + fv_gl)
            res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[lam*(f_gl[gdl_a] + fv_gl[gdl_a]), t_gl[gdl_v]]))
            if res[-1] < tol:
                break
            x_gl[gdl_a] -= spla.spsolve(k_gl[gdl_a][:, gdl_a], R[gdl_a])
        if res[-1] >= tol:
            print(' Newton non converge: md = %d, incremento %d' % (md, n + 1))
        if md == 1:
            storia_md.append(res)
        U = (x_gl - X_gl).reshape(-1, 3)
        uy_nl[n + 1, md] = U[nodi_dx, 1].mean()
        ux_nl[n + 1, md] = U[nodi_dx, 0].mean()
        print(' %5.1f  %6.1f  %4d  %10.4f  ' % (lam, lam*q, len(res) - 1, uy_nl[n + 1, md]) + ''.join(' %.0e' % r for r in res))
    x_fin[md] = x_gl.copy(); p_fin[md] = p_el

j5 = nu_v.index(0.4999)
uy_lin = tab[j5, 3]*tab[j5, 1]                 # freccia lineare mean dilatation, lam = 1
print('\n NON LINEARE (nu = %.4f): bordo dx\n  lambda   uy std    uy md     uy lin    ux md' % nu)
for n in range(nincr + 1):
    L = 0 if n == 0 else lam_v[n - 1]
    print(' %6.2f  %8.4f  %8.4f  %8.4f  %8.4f' % (L, uy_nl[n, 0], uy_nl[n, 1], L*uy_lin, ux_nl[n, 1]))

# Grafici
qq = q*np.r_[0, lam_v]
plt.figure('Curva di carico', figsize=(6, 4))
plt.plot(-uy_nl[:, 0], qq, 'o-', lw=2, label='standard')
plt.plot(-uy_nl[:, 1], qq, 's-', lw=2, label='mean dilatation')
plt.plot(-np.r_[0, lam_v]*uy_lin, qq, 'k--', lw=1.5, label='lineare (mean dil.)')
plt.grid(True); plt.xlabel('-u_y bordo dx'); plt.ylabel('q'); plt.legend(loc='lower right'); plt.tight_layout()
plt.show()

plt.figure('Accorciamento', figsize=(6, 4))
plt.plot(-ux_nl[:, 0], qq, 'o-', lw=2, label='standard')
plt.plot(-ux_nl[:, 1], qq, 's-', lw=2, label='mean dilatation')
plt.grid(True); plt.xlabel('-u_x bordo dx'); plt.ylabel('q'); plt.legend(loc='lower right'); plt.tight_layout()
plt.show()

plt.figure('Locking volumetrico', figsize=(6, 4))
plt.semilogx(0.5 - tab[:, 0], tab[:, 2], 'o-', lw=2, label='Hex8 standard')
plt.semilogx(0.5 - tab[:, 0], tab[:, 3], 'o-', lw=2, label='Hex8 mean dilatation')
plt.axhline(1, color='k', ls='--', lw=1.5, label='soluzione esatta')
plt.gca().invert_xaxis(); plt.grid(True, which='both')
plt.xlabel('0.5 - nu'); plt.ylabel('soluzione numerica / soluzione esatta'); plt.legend(loc='lower left')
plt.title('Trave lineare'); plt.tight_layout()
plt.show()

fig = plt.figure('Pressione', figsize=(12, 4.5))
for md, tit in [(0, 'standard'), (1, 'mean dilatation')]:
    ax = plot_campo_H8(nodes, elements, x_fin[md] - X_gl, 1, p_fin[md], 'p', fig.add_subplot(1, 2, md + 1, projection='3d'))
    ax.view_init(elev=90, azim=-90); ax.set_title('%s: deformata (amp = 1) e pressione' % tit)
plt.show()

plt.figure('Residuo', figsize=(6, 4))
plot_residuo(storia_md, tol)
plt.show()
