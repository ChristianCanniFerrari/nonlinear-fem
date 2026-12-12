# Funzioni del codice FEM per tralicci (in MATLAB: cartella Funzioni/).
# I nodi nei file sono numerati da 1, come in MATLAB.
import numpy as np
import matplotlib.pyplot as plt

def gdl_nodo(n, ndim):
    """gdl (da 0) del nodo n (numerato da 1): in MATLAB ndim*n-(ndim-1) : ndim*n"""
    return list(range(ndim*(n - 1), ndim*n))

def asta_NL(x_el, X_el, info_el):
    """forze interne t_el, eq. (3.19), e matrice tangente k_el, eq. (3.28), dell'asta"""
    E, A = info_el[0], info_el[1]
    L = np.linalg.norm(X_el[1] - X_el[0]); V = A*L
    l = np.linalg.norm(x_el[1] - x_el[0])
    n = (x_el[1] - x_el[0])/l
    tau = E*np.log(l/L)
    T = tau*V/l
    t_el = np.concatenate([-T*n, T*n])
    k = V/l**2*(E - 2*tau)
    k_bb = k*np.outer(n, n) + T/l*np.eye(len(n))
    return t_el, np.block([[k_bb, -k_bb], [-k_bb, k_bb]])

def assemblaggio_NL(k_gl, t_gl, k_el, t_el, node_el, ndim):
    gdl_el = gdl_nodo(node_el[0], ndim) + gdl_nodo(node_el[1], ndim)
    k_gl[np.ix_(gdl_el, gdl_el)] += k_el
    t_gl[gdl_el] += t_el
    return k_gl, t_gl

def forze_tangente(x_gl, X_gl, elements, ndim):
    ngdl = len(x_gl)
    k_gl = np.zeros((ngdl, ngdl)); t_gl = np.zeros(ngdl)
    x = x_gl.reshape(-1, ndim); X = X_gl.reshape(-1, ndim)
    for el in elements:
        node_el = el[1:3].astype(int)
        t_el, k_el = asta_NL(x[node_el - 1], X[node_el - 1], el[3:])
        k_gl, t_gl = assemblaggio_NL(k_gl, t_gl, k_el, t_el, node_el, ndim)
    return t_gl, k_gl

def vincoli(bc, ndim, nnod):
    gdl_v = []; u_ced = np.zeros(ndim*nnod)
    for riga in bc:
        g = gdl_nodo(int(riga[0]), ndim)
        u_ced[g] = riga[ndim + 1: 2*ndim + 1]
        gdl_v += [g[j] for j in range(ndim) if riga[1 + j] == 1]
    gdl_v = np.array(gdl_v); gdl_a = np.setdiff1d(np.arange(ndim*nnod), gdl_v)
    return gdl_a, gdl_v, u_ced[gdl_v]

def carichi(loads, ndim, nnod):
    f_gl = np.zeros(ndim*nnod)
    for riga in loads:
        f_gl[gdl_nodo(int(riga[0]), ndim)] += riga[1:]
    return f_gl

def leggi(nome):
    import os
    c = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dati', nome)
    rd = lambda f: np.loadtxt(os.path.join(c, f + '_' + nome + '.txt'), ndmin=2)
    return rd('nodes'), rd('elements'), rd('bc'), rd('loads')

def plot_deformata(nodes, elements, u, amp, ax=None):
    """deformata colorata con il modulo dello spostamento (2D)"""
    from matplotlib.collections import LineCollection
    ax = ax or plt.gca()
    ux, uy = u[0::2], u[1::2]; u_mag = np.hypot(ux, uy)
    P0 = nodes[:, 1:3]; P = P0 + amp*np.c_[ux, uy]
    seg0 = [[P0[int(e[1]) - 1], P0[int(e[2]) - 1]] for e in elements]
    seg = [[P[int(e[1]) - 1], P[int(e[2]) - 1]] for e in elements]
    ax.add_collection(LineCollection(seg0, colors='0.75', linestyles='--', linewidths=0.6))
    col = [0.5*(u_mag[int(e[1]) - 1] + u_mag[int(e[2]) - 1]) for e in elements]
    lc = LineCollection(seg, array=np.array(col), cmap='turbo', linewidths=1.2)
    ax.add_collection(lc); ax.autoscale(); ax.set_aspect('equal'); ax.grid(True)
    plt.colorbar(lc, ax=ax)
