# Pressione follower su facce Quad4 di Hex8 (versione Python di forma_Q4.m, mat_skew.m, k_el_pressione.m, pressione_H8.m)
import numpy as np
import scipy.sparse as sp

xi_n = np.array([-1., 1., 1., -1.])                     # coordinata xi dei 4 nodi (ordine antiorario)
eta_n = np.array([-1., -1., 1., 1.])                    # coordinata eta dei 4 nodi


def forma_Q4(xi, eta):
    """funzioni di forma del Quad4 e derivate: N (4,), dN (2,4) con righe dN/dxi, dN/deta"""
    N = 0.25*(1 + xi_n*xi)*(1 + eta_n*eta)              # N_a = (1 + xi_a xi)(1 + eta_a eta)/4
    dN = 0.25*np.array([xi_n*(1 + eta_n*eta),           # dN_a/dxi
                        eta_n*(1 + xi_n*xi)])           # dN_a/deta
    return N, dN


def mat_skew(a):
    """matrice antisimmetrica del prodotto vettoriale: a x v = [a]x v"""
    return np.array([[0, -a[2], a[1]],
                     [a[2], 0, -a[0]],
                     [-a[1], a[0], 0]])


def k_el_pressione(p, gp, gw, x_f, tipo):
    """faccia Quad4 con pressione follower p (compressione positiva): k_p (12,12) da sommare a K, f_p (12,) forze"""
    f_p = np.zeros(12)                                  # forze nodali della faccia
    k_p = np.zeros((12, 12))                            # matrice di pressione della faccia
    for i in range(len(gp)):
        for j in range(len(gp)):
            N, dN = forma_Q4(gp[i], gp[j])              # funzioni di forma nel punto di Gauss
            w = gw[i]*gw[j]                             # peso
            x_xi = dN[0] @ x_f                          # dx/dxi
            x_eta = dN[1] @ x_f                         # dx/deta
            n_da = np.cross(x_xi, x_eta)                # x_xi x x_eta
            for a in range(4):
                ia = slice(3*a, 3*a + 3)                # gdl del nodo a
                f_p[ia] -= p*N[a]*n_da*w                # F_a = -p N_a (x_xi x x_eta) w
                for b in range(4):
                    ib = slice(3*b, 3*b + 3)            # gdl del nodo b
                    if tipo == 'simm':
                        k = 0.5*p*(x_xi*(dN[1, a]*N[b] - dN[1, b]*N[a])
                                   - x_eta*(dN[0, a]*N[b] - dN[0, b]*N[a]))*w    # vettore k_p,ab (9.48)
                        k_p[ia, ib] -= mat_skew(k)                                # K_p,ab = -[k]x (9.49)
                    else:
                        k_p[ia, ib] += p*N[a]*(dN[1, b]*mat_skew(x_xi) - dN[0, b]*mat_skew(x_eta))*w   # esatta
    return k_p, f_p


def pressione_H8(x_gl, press, nnod, gp, gw, lam, tipo):
    """forze e matrice (sparsa) della pressione follower; press = [ID, n1, n2, n3, n4, p] (nodi da 1)"""
    nf = press.shape[0]
    I = np.zeros((nf, 144), int); J = np.zeros((nf, 144), int); V = np.zeros((nf, 144))
    fp_gl = np.zeros(3*nnod)
    x = x_gl.reshape(-1, 3)                             # posizioni attuali, una riga per nodo
    for i in range(nf):
        node_f = press[i, 1:5].astype(int) - 1          # nodi della faccia
        gdl_f = (3*node_f[:, None] + np.arange(3)).ravel()   # loro gdl
        k_f, f_f = k_el_pressione(lam*press[i, 5], gp, gw, x[node_f], tipo)
        I[i] = np.repeat(gdl_f, 12); J[i] = np.tile(gdl_f, 12); V[i] = k_f.ravel()
        fp_gl[gdl_f] += f_f                             # assembla le forze
    kp_gl = sp.csc_matrix((V.ravel(), (I.ravel(), J.ravel())), shape=(3*nnod, 3*nnod))
    return fp_gl, kp_gl
