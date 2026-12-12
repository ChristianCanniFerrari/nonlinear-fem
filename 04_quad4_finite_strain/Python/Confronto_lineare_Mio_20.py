# Confronto lineare / non lineare sull'esercizio Mio 20 (telaio a gradini con molle e cedimento):
# per carichi piccoli le due soluzioni devono coincidere, per carichi grandi si separano.
# Si cerca lo spostamento oltre il quale l'ipotesi di piccoli spostamenti non e' piu' affidabile.
import numpy as np
import matplotlib.pyplot as plt
from funzioni_Q4_NL import (Gauss, leggi, carichi, vincoli, forze_tangente_Quad4, k_el_Q_4,
                            assemblaggio_Q4_NL, gdl_nodo, derivate, plot_deformata_Q4)

## 1. Dati (come main_Mio_20_NL)
elements, nodes, bc, loads, materials, kc = leggi('Mio_20_NL')
nel = elements.shape[0]
nnod = nodes.shape[0]
bvol = np.zeros((nel, 2))
bvol[[4, 6], 0] = 20
bvol[5, 1] = -20
f_gl = carichi(loads, nnod)
gdl_a, gdl_v, u_v = vincoli(bc, nnod)
gp, gw = Gauss(-1, 1, 2)
X_gl = nodes[:, 1:3].ravel()
nodo_c = 16                                     # nodo di controllo (estremo libero, in alto)
L_rif = 10.0                                    # ingombro orizzontale della struttura

## 2. Soluzione lineare con il carico di riferimento (lam = 1), come nel main lineare
k_gl = np.zeros((2*nnod, 2*nnod)); f_lin = f_gl.copy()
for i, el in enumerate(elements):
    node_el = el[2:6].astype(int)
    k_el, f_el = k_el_Q_4(materials[int(el[1]) - 1, 1:3], bvol[i, 0], bvol[i, 1], gp, gw, nodes[node_el - 1, 1:3])
    k_gl, _, f_lin = assemblaggio_Q4_NL(k_gl, np.zeros(2*nnod), f_lin, k_el, np.zeros(8), f_el, node_el)
for riga in kc:
    g = gdl_nodo(int(riga[0])); k_gl[g, g] += riga[1:3]
u_lin = np.zeros(2*nnod); u_lin[gdl_v] = u_v
u_lin[gdl_a] = np.linalg.solve(k_gl[np.ix_(gdl_a, gdl_a)], f_lin[gdl_a] - k_gl[np.ix_(gdl_a, gdl_v)] @ u_v)


def rotazione_max(u):
    """massima rotazione rigida degli elementi (al centro): F = R U, in 2D theta = atan2(F21 - F12, F11 + F22)"""
    _, dN_dxi = derivate(0.0, 0.0)
    x = nodes[:, 1:3] + np.c_[u[0::2], u[1::2]]
    th = 0.0
    for el in elements:
        ne = el[2:6].astype(int) - 1
        F = x[ne].T @ np.linalg.solve(dN_dxi @ nodes[ne, 1:3], dN_dxi).T
        th = max(th, abs(np.arctan2(F[1, 0] - F[0, 1], F[0, 0] + F[1, 1])))
    return np.degrees(th)


## 3. Percorso non lineare: per ogni lam si riparte dalla configurazione del lam precedente
lam_v = np.r_[np.logspace(-4, -1, 7), 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
dlam_max = 0.1                                  # passo massimo tra due configurazioni di equilibrio
tol = 1e-10
x_gl = X_gl.copy(); lam_prec = 0.0
tab = []
u_def = {}                                       # spostamenti salvati per le deformate
for lam in lam_v:
    nsub = int(np.ceil((lam - lam_prec)/dlam_max - 1e-9))
    for s in range(1, nsub + 1):
        lam_s = lam_prec + s*(lam - lam_prec)/nsub
        x_gl[gdl_v] = X_gl[gdl_v] + lam_s*u_v
        for k in range(30):
            t_gl, k_g, fv_gl = forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw)
            R = t_gl - lam_s*(f_gl + fv_gl)
            if np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[lam_s*(f_gl + fv_gl)[gdl_a], t_gl[gdl_v]]) < tol:
                break
            x_gl[gdl_a] -= np.linalg.solve(k_g[np.ix_(gdl_a, gdl_a)], R[gdl_a])
    lam_prec = lam
    u = x_gl - X_gl
    u_l = lam*u_lin
    err = np.abs(u - u_l).max()/np.abs(u).max()             # errore del lineare rispetto al non lineare
    d = np.hypot(u[0::2], u[1::2]).max()/L_rif               # spostamento massimo / L
    tab.append([lam, d, rotazione_max(u), u[2*nodo_c - 2], u[2*nodo_c - 1], u_l[2*nodo_c - 1], err])
    u_def[lam] = u.copy()
tab = np.array(tab)

## 4. Tabella e soglie
print('      lam   |u|max/L  rot [gradi]        ux16 NL     uy16 NL     uy16 lin   errore lin')
for r in tab:
    print('%9.3g  %9.5f  %10.2f  %13.5f  %10.5f  %11.5f  %11.2e' % tuple(r))
print('\nerrore/lam per lam piccoli (deve essere costante):', ' '.join('%.3f' % (r[6]/r[0]) for r in tab[:5]))
for e_s in [0.01, 0.05, 0.10]:
    d_s = np.exp(np.interp(np.log(e_s), np.log(tab[:, 6]), np.log(tab[:, 1])))
    th_s = np.interp(np.log(e_s), np.log(tab[:, 6]), tab[:, 2])
    print('errore %3.0f%%  ->  |u|max/L = %.3f   (rotazione massima circa %.1f gradi)' % (100*e_s, d_s, th_s))

## 5. Figure: errore, curva carico-spostamento, deformate
plt.figure(figsize=(5.4, 4.0))
plt.loglog(tab[:, 1], tab[:, 6], 'o-', label='errore del lineare')
plt.loglog(tab[:4, 1], tab[:4, 6]*0 + tab[0, 6]*tab[:4, 1]/tab[0, 1], 'k:', label='pendenza 1')
for e_s, c in [(0.01, 'g'), (0.05, 'orange'), (0.10, 'r')]:
    plt.axhline(e_s, color=c, ls='--', lw=1, label='%d%%' % round(100*e_s))
plt.grid(True, which='both', alpha=0.4); plt.xlabel('|u|max / L'); plt.ylabel('max|u_NL - u_lin| / max|u_NL|')
plt.legend(fontsize=8); plt.show()

plt.figure(figsize=(5.4, 4.0))
plt.plot(tab[:, 4], tab[:, 0], 'o-', label='non lineare')
plt.plot(tab[:, 5], tab[:, 0], '--', label='lineare')
plt.grid(True); plt.xlabel('u_y nodo 16'); plt.ylabel('lambda'); plt.legend(); plt.show()

fig, ax = plt.subplots(1, 2, figsize=(10, 4.0))
lam = 1.0
plot_deformata_Q4(nodes, elements, lam*u_lin, 1, ax[0]); ax[0].set_title('lineare, lam = %g' % lam)
plot_deformata_Q4(nodes, elements, u_def[lam], 1, ax[1]); ax[1].set_title('non lineare, lam = %g' % lam)
plt.show()
