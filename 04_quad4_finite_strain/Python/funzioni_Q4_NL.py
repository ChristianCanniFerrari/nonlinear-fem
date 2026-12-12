# Funzioni del Quad4 a deformazioni finite (in MATLAB: cartella function/, un file per funzione).
# Stessi nomi e stessi argomenti dei file .m; i nodi nei file di dati sono numerati da 1.
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection


def Gauss(a, b, n):
    """punti e pesi di Gauss-Legendre su [a, b] (Gauss.m)"""
    z, w = np.polynomial.legendre.leggauss(n)
    return 0.5*(b + a) + 0.5*(b - a)*z, 0.5*(b - a)*w


def gdl_nodo(n):
    """gdl (da 0) del nodo n: in MATLAB 2*n-1 : 2*n"""
    return [2*n - 2, 2*n - 1]


def derivate(xi, eta):
    """funzioni di forma del Quad4 e derivate rispetto a (xi, eta)"""
    N = 0.25*np.array([(1 - xi)*(1 - eta), (1 + xi)*(1 - eta), (1 + xi)*(1 + eta), (1 - xi)*(1 + eta)])
    dN_dxi = 0.25*np.array([[-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)],
                            [-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)]])
    return N, dN_dxi


def matrice_B(dN_dx):
    B = np.zeros((3, 8))
    B[0, 0::2] = dN_dx[0]; B[1, 1::2] = dN_dx[1]
    B[2, 0::2] = dN_dx[1]; B[2, 1::2] = dN_dx[0]
    return B


def matrice_A(N):
    A = np.zeros((2, 8))
    A[0, 0::2] = N; A[1, 1::2] = N
    return A


def k_el_Q_4(info_el, bx, by, gp, gw, coord_el):
    """Quad4 lineare (k_el_Q_4.m)"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    C = np.array([[lam + 2*mu, lam, 0], [lam, lam + 2*mu, 0], [0, 0, mu]])
    k_el = np.zeros((8, 8)); f_el = np.zeros(8)
    for ig in range(len(gw)):
        for jg in range(len(gw)):
            N, dN_dxi = derivate(gp[ig], gp[jg])
            J = dN_dxi @ coord_el
            dN_dx = np.linalg.solve(J, dN_dxi)
            B = matrice_B(dN_dx); A = matrice_A(N)
            gwt = gw[ig]*gw[jg]*np.linalg.det(J)
            k_el += B.T @ C @ B*gwt
            f_el += A.T @ np.array([bx, by])*gwt
    return k_el, f_el


def k_el_Q4_NL(info_el, bx, by, gp, gw, coord_el, coord_el_def):
    """Quad4 a deformazioni finite (k_el_Q4_NL.m): tangente K_c + K_sigma, forze interne, forze di volume"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    k_el = np.zeros((8, 8)); t_el = np.zeros(8); f_el = np.zeros(8)
    for ig in range(len(gw)):
        for jg in range(len(gw)):
            N, dN_dxi = derivate(gp[ig], gp[jg])
            J = dN_dxi @ coord_el                           # jacobiano iniziale
            detJ = np.linalg.det(J)
            dN_dX = np.linalg.solve(J, dN_dxi)              # derivate rispetto a X
            F = coord_el_def.T @ dN_dX.T                    # gradiente di deformazione
            detF = np.linalg.det(F)                         # J = dv/dV
            dN_dx = np.linalg.solve(F.T, dN_dX)             # derivate rispetto a x
            b = F @ F.T                                     # Cauchy-Green sinistro
            sigma = mu/detF*(b - np.eye(2)) + lam/detF*np.log(detF)*np.eye(2)
            lam_p = lam/detF                                # costanti efficaci
            mu_p = (mu - lam*np.log(detF))/detF
            C = np.array([[lam_p + 2*mu_p, lam_p, 0], [lam_p, lam_p + 2*mu_p, 0], [0, 0, mu_p]])
            B = matrice_B(dN_dx)
            G = dN_dx.T @ sigma @ dN_dx                     # G(a,b) = grad N_a . sigma grad N_b
            A = matrice_A(N)
            gwt = gw[ig]*gw[jg]*detJ                        # dV
            dv = detF*gwt                                   # dv = J dV
            k_el += B.T @ C @ B*dv                          # K_c
            k_el += np.kron(G, np.eye(2))*dv                # K_sigma
            t_el += B.T @ np.array([sigma[0, 0], sigma[1, 1], sigma[0, 1]])*dv
            f_el += A.T @ np.array([bx, by])*gwt
    return k_el, t_el, f_el


def assemblaggio_Q4_NL(k_gl, t_gl, f_gl, k_el, t_el, f_el, nodes_el):
    gdl_el = sum([gdl_nodo(int(n)) for n in nodes_el], [])
    k_gl[np.ix_(gdl_el, gdl_el)] += k_el
    t_gl[gdl_el] += t_el
    f_gl[gdl_el] += f_el
    return k_gl, t_gl, f_gl


def forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw):
    nnod = nodes.shape[0]
    k_gl = np.zeros((2*nnod, 2*nnod)); t_gl = np.zeros(2*nnod); fv_gl = np.zeros(2*nnod)
    X_gl = nodes[:, 1:3].ravel()
    x = x_gl.reshape(-1, 2)
    for i, el in enumerate(elements):
        node_el = el[2:6].astype(int)
        coord_el = nodes[node_el - 1, 1:3]
        coord_el_def = x[node_el - 1]
        info_el = materials[int(el[1]) - 1, 1:3]
        k_el, t_el, f_el = k_el_Q4_NL(info_el, bvol[i, 0], bvol[i, 1], gp, gw, coord_el, coord_el_def)
        k_gl, t_gl, fv_gl = assemblaggio_Q4_NL(k_gl, t_gl, fv_gl, k_el, t_el, f_el, node_el)
    for riga in kc:                                         # molle: t = kc*u, k = kc
        g = gdl_nodo(int(riga[0]))
        t_gl[g] += riga[1:3]*(x_gl[g] - X_gl[g])
        k_gl[g, g] += riga[1:3]
    return t_gl, k_gl, fv_gl


def carichi(loads, nnod):
    f_gl = np.zeros(2*nnod)
    for riga in loads:
        f_gl[gdl_nodo(int(riga[0]))] += riga[1:3]
    return f_gl


def vincoli(bc, nnod):
    gdl_v = []; uced = np.zeros(2*nnod)
    for riga in bc:
        g = gdl_nodo(int(riga[0]))
        uced[g] += riga[3:5]
        gdl_v += [g[j] for j in range(2) if riga[1 + j] == 1]
    gdl_v = np.array(gdl_v); gdl_a = np.setdiff1d(np.arange(2*nnod), gdl_v)
    return gdl_a, gdl_v, uced[gdl_v]


def tensioni_Quad4_NL(info_el, gp, coord_el, coord_el_def):
    """tensioni di Cauchy [sxx, syy, sxy] nei punti di Gauss"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    s_gp = []
    for xi in gp:
        for eta in gp:
            _, dN_dxi = derivate(xi, eta)
            dN_dX = np.linalg.solve(dN_dxi @ coord_el, dN_dxi)
            F = coord_el_def.T @ dN_dX.T; detF = np.linalg.det(F)
            sigma = mu/detF*(F @ F.T - np.eye(2)) + lam/detF*np.log(detF)*np.eye(2)
            s_gp.append([sigma[0, 0], sigma[1, 1], sigma[0, 1]])
    return np.array(s_gp)


def leggi(nome):
    """legge i file di dati di Es_<nome> (accanto allo script)"""
    c = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Es_' + nome)
    rd = lambda f: np.loadtxt(os.path.join(c, f + '_' + nome + '.txt'), ndmin=2)
    return rd('elements'), rd('nodes'), rd('bc'), rd('loads'), rd('materials'), rd('kc')


def scrivi(nome, **dati):
    """scrive i file di dati in Es_<nome> (come writematrix)"""
    c = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Es_' + nome)
    os.makedirs(c, exist_ok=True)
    for tipo, A in dati.items():
        np.savetxt(os.path.join(c, tipo + '_' + nome + '.txt'), np.atleast_2d(A) + 0.0, fmt='%.15g')


def plot_deformata_Q4(nodes, elements, u, amp, ax=None):
    """deformata colorata con |u|, configurazione iniziale tratteggiata"""
    ax = ax or plt.gca()
    ux, uy = u[0::2], u[1::2]; u_mag = np.hypot(ux, uy)
    coord_ind = nodes[:, 1:3]; coord_def = coord_ind + amp*np.c_[ux, uy]
    connet = elements[:, 2:6].astype(int) - 1
    lw = 0.5 if len(elements) <= 400 else 0.12               # mesh fitte: linee sottili
    pc = PolyCollection(coord_def[connet], array=u_mag[connet].mean(axis=1), cmap='turbo',
                        edgecolors='k', linewidths=lw)
    ax.add_collection(pc)
    ax.add_collection(PolyCollection(coord_ind[connet], facecolors='none', edgecolors='0.5',
                                     linestyles='--', linewidths=1.4*lw, zorder=3))
    ax.autoscale(); ax.set_aspect('equal'); ax.grid(True)
    plt.colorbar(pc, ax=ax, shrink=0.8)


def plot_J_Q4(nodes, elements, u, ax=None):
    """J = det F al centro di ogni elemento, sulla deformata"""
    ax = ax or plt.gca()
    coord_def = nodes[:, 1:3] + np.c_[u[0::2], u[1::2]]
    _, dN_dxi = derivate(0.0, 0.0)
    J_el = []
    for el in elements:
        ne = el[2:6].astype(int) - 1
        dN_dX = np.linalg.solve(dN_dxi @ nodes[ne, 1:3], dN_dxi)
        J_el.append(np.linalg.det(coord_def[ne].T @ dN_dX.T))
    J_el = np.array(J_el)
    pc = PolyCollection(coord_def[elements[:, 2:6].astype(int) - 1], array=J_el, cmap='turbo',
                        edgecolors='k', linewidths=0.4 if len(elements) <= 400 else 0.1)
    ax.add_collection(pc); ax.autoscale(); ax.set_aspect('equal'); ax.grid(True)
    plt.colorbar(pc, ax=ax, shrink=0.8)
    emin = int(np.argmin(J_el))
    ax.set_title('J = det F  (min %.3f nell\'elemento %d, max %.3f)' % (J_el[emin], emin + 1, J_el.max()))
    return J_el


def plot_residuo(storia, tol, ax=None):
    """storia del residuo di Newton in scala logaritmica, una curva per incremento"""
    ax = ax or plt.gca()
    colori = plt.cm.turbo(np.linspace(0, 1, len(storia)))
    for n, r in enumerate(storia):
        if len(r):
            ax.semilogy(range(len(r)), r, 'o-', color=colori[n], lw=1.2, ms=3)
    ax.axhline(tol, color='k', ls='--', lw=0.8)
    ax.set_xlabel('iterazione k'); ax.set_ylabel('|R| / |F|'); ax.grid(True)
    sm = plt.cm.ScalarMappable(cmap='turbo', norm=plt.Normalize(0.5, len(storia) + 0.5))
    plt.colorbar(sm, ax=ax, label='incremento')
    print('\n incr  p = log(r_{k+1})/log(r_k)   (solo per r_k < 0.1)')
    for n, r in enumerate(storia):
        r = np.array(r); k = np.where(r[:-1] < 1e-1)[0]
        print(' %4d ' % (n + 1) + ''.join(' %5.2f' % p for p in np.log10(r[k + 1])/np.log10(r[k])))
