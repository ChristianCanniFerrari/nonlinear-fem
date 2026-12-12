# Funzioni dell'elemento Hex8 (versione Python delle function MATLAB in MatLab/function)
import os
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# segni delle coordinate di riferimento dei nodi: nodi 1-4 sulla faccia zeta = -1, 5-8 su zeta = +1
xa = np.array([-1, 1, 1, -1, -1, 1, 1, -1.])
ea = np.array([-1, -1, 1, 1, -1, -1, 1, 1.])
za = np.array([-1, -1, -1, -1, 1, 1, 1, 1.])


def Gauss(a, b, n):
    """punti e pesi di Gauss-Legendre su [a, b] (Gauss.m)"""
    z, w = np.polynomial.legendre.leggauss(n)
    return 0.5*(b + a) + 0.5*(b - a)*z, 0.5*(b - a)*w


def gdl_nodo(n):
    """gdl (da 0) del nodo n: in MATLAB 3*n-2 : 3*n"""
    return [3*n - 3, 3*n - 2, 3*n - 1]


def forma_H8(xi, eta, zeta):
    """funzioni di forma del Hex8 (1x8) e derivate rispetto a (xi, eta, zeta) (3x8) (forma_H8.m)"""
    N = 1/8*(1 + xa*xi)*(1 + ea*eta)*(1 + za*zeta)
    dN_dxi = 1/8*np.array([xa*(1 + ea*eta)*(1 + za*zeta),
                           ea*(1 + xa*xi)*(1 + za*zeta),
                           za*(1 + xa*xi)*(1 + ea*eta)])
    return N, dN_dxi


def matrice_B_H8(dN_dx):
    """B 6x24, deformazioni [e11 e22 e33 2e12 2e13 2e23]"""
    B = np.zeros((6, 24))
    B[0, 0::3] = dN_dx[0]
    B[1, 1::3] = dN_dx[1]
    B[2, 2::3] = dN_dx[2]
    B[3, 0::3] = dN_dx[1]; B[3, 1::3] = dN_dx[0]
    B[4, 0::3] = dN_dx[2]; B[4, 2::3] = dN_dx[0]
    B[5, 1::3] = dN_dx[2]; B[5, 2::3] = dN_dx[1]
    return B


def matrice_A_H8(N):
    """A 3x24, u = A u_el"""
    A = np.zeros((3, 24))
    A[0, 0::3] = N; A[1, 1::3] = N; A[2, 2::3] = N
    return A


def k_el_H8(info_el, bx, by, bz, gp, gw, coord_el):
    """Hex8 lineare (k_el_H8.m): rigidezza 24x24 e forze di volume 24x1"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    C = lam*np.block([[np.ones((3, 3)), np.zeros((3, 3))], [np.zeros((3, 6))]]) + mu*np.diag([2, 2, 2, 1, 1, 1.])
    k_el = np.zeros((24, 24)); f_el = np.zeros(24)
    ng = len(gw)
    for ig in range(ng):
        for jg in range(ng):
            for kg in range(ng):
                N, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])
                J = dN_dxi @ coord_el                       # (dX/dxi)^T
                detJ = np.linalg.det(J)
                dN_dx = np.linalg.solve(J, dN_dxi)          # derivate rispetto a X
                B = matrice_B_H8(dN_dx); A = matrice_A_H8(N)
                gwt = gw[ig]*gw[jg]*gw[kg]*detJ             # dV
                k_el += B.T @ C @ B*gwt
                f_el += A.T @ np.array([bx, by, bz])*gwt
    return k_el, f_el


def matrice_D(lam, mu):
    """matrice 6x6 con coefficienti (lam, mu): lineare con (lambda, mu), neo-Hookeano con (lambda', mu')"""
    return lam*np.block([[np.ones((3, 3)), np.zeros((3, 3))], [np.zeros((3, 6))]]) + mu*np.diag([2, 2, 2, 1, 1, 1.])


def k_el_H8_NL(info_el, bx, by, bz, gp, gw, coord_el, coord_el_def):
    """Hex8 a deformazioni finite (k_el_H8_NL.m): tangente K_c + K_sigma, forze interne T, forze di volume"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    k_el = np.zeros((24, 24)); t_el = np.zeros(24); f_el = np.zeros(24)
    ng = len(gw)
    for ig in range(ng):
        for jg in range(ng):
            for kg in range(ng):
                N, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])
                J = dN_dxi @ coord_el                       # (dX/dxi)^T
                detJ = np.linalg.det(J)
                dN_dX = np.linalg.solve(J, dN_dxi)          # derivate rispetto a X
                F = coord_el_def.T @ dN_dX.T                # gradiente di deformazione
                detF = np.linalg.det(F)                     # J = dv/dV
                dN_dx = np.linalg.solve(F.T, dN_dX)         # derivate rispetto a x
                b = F @ F.T
                sigma = mu/detF*(b - np.eye(3)) + lam/detF*np.log(detF)*np.eye(3)
                s_v = np.array([sigma[0, 0], sigma[1, 1], sigma[2, 2], sigma[0, 1], sigma[0, 2], sigma[1, 2]])
                lam_p = lam/detF; mu_p = (mu - lam*np.log(detF))/detF
                D = matrice_D(lam_p, mu_p)
                B = matrice_B_H8(dN_dx)
                G = dN_dx.T @ sigma @ dN_dx                 # G(a,b) = grad N_a . sigma grad N_b
                A = matrice_A_H8(N)
                gwt = gw[ig]*gw[jg]*gw[kg]*detJ             # dV
                dv = detF*gwt                               # dv = J dV
                k_el += B.T @ D @ B*dv + np.kron(G, np.eye(3))*dv
                t_el += B.T @ s_v*dv
                f_el += A.T @ np.array([bx, by, bz])*gwt
    return k_el, t_el, f_el


def forze_tangente_H8(x_gl, nodes, elements, materials, kc, bvol, gp, gw):
    """forze interne, tangente (sparsa) e forze di volume di tutta la struttura (forze_tangente_H8.m)"""
    nnod = nodes.shape[0]; nel = elements.shape[0]
    I = np.zeros((576, nel), dtype=int); Jc = np.zeros((576, nel), dtype=int); V = np.zeros((576, nel))
    t_gl = np.zeros(3*nnod); fv_gl = np.zeros(3*nnod)
    X_gl = nodes[:, 1:4].ravel(); x = x_gl.reshape(-1, 3)
    for i in range(nel):
        node_el = elements[i, 2:10].astype(int)
        gdl_el = np.array([gdl_nodo(n) for n in node_el]).ravel()
        mat = materials[int(elements[i, 1]) - 1, 1:3]
        k_el, t_el, f_el = k_el_H8_NL(mat, bvol[i, 0], bvol[i, 1], bvol[i, 2], gp, gw,
                                      nodes[node_el - 1, 1:4], x[node_el - 1])
        I[:, i] = np.tile(gdl_el, 24); Jc[:, i] = np.repeat(gdl_el, 24); V[:, i] = k_el.ravel(order='F')
        t_gl[gdl_el] += t_el; fv_gl[gdl_el] += f_el
    k_gl = sp.csc_matrix((V.ravel(order='F'), (I.ravel(order='F'), Jc.ravel(order='F'))), shape=(3*nnod, 3*nnod))
    if np.any(kc[:, 1:4]):                                  # molle concentrate
        d = np.zeros(3*nnod)
        for r in kc:
            g = gdl_nodo(int(r[0])); d[g] += r[1:4]
            t_gl[g] += r[1:4]*(x_gl[g] - X_gl[g])
        k_gl = k_gl + sp.diags(d)
    return t_gl, k_gl.tocsc(), fv_gl


def tensioni_H8_NL(info_el, gp, coord_el, coord_el_def):
    """tensioni di Cauchy [s11 s22 s33 s12 s13 s23] e J nei punti di Gauss (tensioni_H8_NL.m)"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    s_gp = []; J_gp = []
    for xi in gp:
        for eta in gp:
            for zeta in gp:
                _, dN_dxi = forma_H8(xi, eta, zeta)
                dN_dX = np.linalg.solve(dN_dxi @ coord_el, dN_dxi)
                F = coord_el_def.T @ dN_dX.T; detF = np.linalg.det(F)
                sigma = mu/detF*(F @ F.T - np.eye(3)) + lam/detF*np.log(detF)*np.eye(3)
                s_gp.append([sigma[0, 0], sigma[1, 1], sigma[2, 2], sigma[0, 1], sigma[0, 2], sigma[1, 2]])
                J_gp.append(detF)
    return np.array(s_gp), np.array(J_gp)


def mesh_H8(Lx, Ly, Lz, nx, ny, nz):
    """parallelepipedo [0,Lx]x[0,Ly]x[0,Lz] diviso in nx x ny x nz Hex8 (mesh_H8.m)"""
    xs = np.linspace(0, Lx, nx + 1); ys = np.linspace(0, Ly, ny + 1); zs = np.linspace(0, Lz, nz + 1)
    idn = lambda i, j, k: k*(nx + 1)*(ny + 1) + j*(nx + 1) + i + 1
    nodes = np.array([[idn(i, j, k), xs[i], ys[j], zs[k]]
                      for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)])
    elements = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                e = k*nx*ny + j*nx + i + 1
                elements.append([e, 1,
                                 idn(i, j, k), idn(i + 1, j, k), idn(i + 1, j + 1, k), idn(i, j + 1, k),
                                 idn(i, j, k + 1), idn(i + 1, j, k + 1), idn(i + 1, j + 1, k + 1), idn(i, j + 1, k + 1)])
    return nodes, np.array(elements)


def estrudi_Q4(nodes2, elements2, t):
    """strato di Hex8 di spessore t da una mesh di Quad4: nodo n -> n (Z=0) e n+nnod (Z=t) (estrudi_Q4.m)"""
    nnod2 = nodes2.shape[0]
    nodes = np.r_[np.c_[nodes2[:, 0], nodes2[:, 1:3], np.zeros(nnod2)],
                  np.c_[nodes2[:, 0] + nnod2, nodes2[:, 1:3], t*np.ones(nnod2)]]
    elements = np.c_[elements2[:, 0:6], elements2[:, 2:6] + nnod2]
    return nodes, elements


def controlla_mesh_H8(nodes, elements, gp, gw):
    """volume di ogni elemento e minimo di det J nei punti di Gauss (controlla_mesh_H8.m)"""
    nel = elements.shape[0]; ng = len(gw)
    vol = np.zeros(nel); detJ_min = np.full(nel, np.inf)
    for i in range(nel):
        coord_el = nodes[elements[i, 2:10].astype(int) - 1, 1:4]
        for ig in range(ng):
            for jg in range(ng):
                for kg in range(ng):
                    _, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])
                    detJ = np.linalg.det(dN_dxi @ coord_el)
                    vol[i] += gw[ig]*gw[jg]*gw[kg]*detJ
                    detJ_min[i] = min(detJ_min[i], detJ)
    return vol, detJ_min


def carichi_H8(loads, nnod):
    """vettore dei carichi nodali (carichi_H8.m): loads = [n, Fx, Fy, Fz]"""
    f_gl = np.zeros(3*nnod)
    for r in loads:
        f_gl[gdl_nodo(int(r[0]))] += r[1:4]
    return f_gl


def vincoli_H8(bc, nnod):
    """gdl liberi, vincolati e spostamenti imposti (vincoli_H8.m): bc = [n, fx, fy, fz, ux, uy, uz]"""
    gdl_v = []; u_v = []
    for r in bc:
        g = gdl_nodo(int(r[0]))
        for c in range(3):
            if r[1 + c] == 1:
                gdl_v.append(g[c]); u_v.append(r[4 + c])
    gdl_v = np.array(gdl_v, dtype=int); u_v = np.array(u_v)
    gdl_a = np.setdiff1d(np.arange(3*nnod), gdl_v)
    return gdl_a, gdl_v, u_v


def soluzione_lineare_H8(nodes, elements, materials, kc, bvol, f_gl, gdl_a, gdl_v, u_v, gp, gw):
    """assemblaggio (matrice sparsa) e soluzione del problema lineare (soluzione_lineare_H8.m)
       restituisce spostamenti u, reazioni R = K u - f e matrice K"""
    nnod = nodes.shape[0]; nel = elements.shape[0]
    I = np.zeros((576, nel), dtype=int); J = np.zeros((576, nel), dtype=int); V = np.zeros((576, nel))
    f_tot = f_gl.copy()
    for i in range(nel):
        node_el = elements[i, 2:10].astype(int)
        gdl_el = np.array([gdl_nodo(n) for n in node_el]).ravel()
        mat = materials[int(elements[i, 1]) - 1, 1:3]
        k_el, f_el = k_el_H8(mat, bvol[i, 0], bvol[i, 1], bvol[i, 2], gp, gw, nodes[node_el - 1, 1:4])
        I[:, i] = np.tile(gdl_el, 24)                  # come k_el(:) in MATLAB (per colonne)
        J[:, i] = np.repeat(gdl_el, 24)
        V[:, i] = k_el.ravel(order='F')
        f_tot[gdl_el] += f_el
    k_gl = sp.csc_matrix((V.ravel(order='F'), (I.ravel(order='F'), J.ravel(order='F'))), shape=(3*nnod, 3*nnod))
    k_gl = k_gl.tolil()
    for r in kc:                                       # molle concentrate
        g = gdl_nodo(int(r[0]))
        for c in range(3):
            k_gl[g[c], g[c]] += r[1 + c]
    k_gl = k_gl.tocsc()
    u = np.zeros(3*nnod); u[gdl_v] = u_v
    rhs = f_tot[gdl_a] - k_gl[gdl_a][:, gdl_v] @ u_v
    u[gdl_a] = spla.spsolve(k_gl[gdl_a][:, gdl_a], rhs)
    R = k_gl @ u - f_tot
    return u, R, k_gl


def tensioni_H8(info_el, gp, coord_el, u_el):
    """tensioni lineari nei punti di Gauss (tensioni_H8.m): righe [s11 s22 s33 s12 s13 s23]"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    C = lam*np.block([[np.ones((3, 3)), np.zeros((3, 3))], [np.zeros((3, 6))]]) + mu*np.diag([2, 2, 2, 1, 1, 1.])
    sig = []
    for xi in gp:
        for eta in gp:
            for zeta in gp:
                _, dN_dxi = forma_H8(xi, eta, zeta)
                dN_dx = np.linalg.solve(dN_dxi @ coord_el, dN_dxi)
                sig.append(C @ matrice_B_H8(dN_dx) @ u_el)
    return np.array(sig)


facce_H8 = np.array([[1, 2, 3, 4], [5, 6, 7, 8], [1, 2, 6, 5], [2, 3, 7, 6], [3, 4, 8, 7], [4, 1, 5, 8]]) - 1


def plot_deformata_H8(nodes, elements, u, amp, ax=None):
    """deformata (facce esterne colorate con |u|) e configurazione iniziale in grigio (plot_deformata_H8.m)"""
    if ax is None:
        ax = plt.gcf().add_subplot(projection='3d')
    conn = elements[:, 2:10].astype(int) - 1
    F = conn[:, facce_H8].reshape(-1, 4)               # tutte le facce di tutti gli elementi
    _, ic, cnt = np.unique(np.sort(F, axis=1), axis=0, return_inverse=True, return_counts=True)
    F = F[cnt[ic.ravel()] == 1]                        # solo le facce esterne (compaiono una volta)
    X = nodes[:, 1:4]; U = u.reshape(-1, 3); x = X + amp*U
    u_mag = np.linalg.norm(U, axis=1)
    ax.add_collection3d(Poly3DCollection(X[F], facecolors=(1, 1, 1, 0), edgecolors=(0.7, 0.7, 0.7), linewidths=0.4))
    pc = Poly3DCollection(x[F], cmap='jet', edgecolors='k', linewidths=0.3)
    pc.set_array(u_mag[F].mean(axis=1)); ax.add_collection3d(pc)
    tutto = np.r_[X, x]; c = tutto.mean(0); r = (tutto.max(0) - tutto.min(0)).max()/2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_xlabel('X'); ax.set_ylabel('Y'); ax.set_zlabel('Z')
    plt.colorbar(pc, ax=ax, shrink=0.6, label='|u|')
    return ax


def dati_Mensola_H8(L, b, h, nx, ny, nz, E, nu, P):
    """mensola [0,L] x [0,b] x [0,h] (larghezza b lungo Y, altezza h lungo Z) incastrata in X = 0,
       carico P verso -Z distribuito sulla faccia X = L (dati_Mensola_H8.m)"""
    nodes, elements = mesh_H8(L, b, h, nx, ny, nz)
    X = nodes[:, 1:4]
    incastro = nodes[np.abs(X[:, 0]) < 1e-9, 0]
    bc = np.c_[incastro, np.ones((len(incastro), 3)), np.zeros((len(incastro), 3))]
    wy = np.ones(ny + 1); wy[[0, -1]] = 0.5; wy = wy/wy.sum()       # pesi nodali della faccia (bilineare)
    wz = np.ones(nz + 1); wz[[0, -1]] = 0.5; wz = wz/wz.sum()
    idn = lambda i, j, k: k*(nx + 1)*(ny + 1) + j*(nx + 1) + i + 1
    loads = np.array([[idn(nx, j, k), 0, 0, -P*wy[j]*wz[k]] for k in range(nz + 1) for j in range(ny + 1)])
    kc = np.array([[1, 0, 0, 0]])                                   # nessuna molla
    materials = np.array([[1, E, nu]])
    return nodes, elements, bc, loads, kc, materials


def plot_campo_H8(nodes, elements, u, amp, val_el, etichetta, ax=None):
    """deformata con le facce esterne colorate con un valore per elemento (J, von Mises, p, ...) (plot_campo_H8.m)"""
    if ax is None:
        ax = plt.gcf().add_subplot(projection='3d')
    conn = elements[:, 2:10].astype(int) - 1
    nel = conn.shape[0]
    F = conn[:, facce_H8].reshape(-1, 4); el = np.repeat(np.arange(nel), 6)     # faccia e suo elemento
    _, ic, cnt = np.unique(np.sort(F, axis=1), axis=0, return_inverse=True, return_counts=True)
    esterne = cnt[ic.ravel()] == 1
    F = F[esterne]; el = el[esterne]
    x = nodes[:, 1:4] + amp*u.reshape(-1, 3)
    pc = Poly3DCollection(x[F], cmap='turbo', edgecolors='k', linewidths=0.3)
    pc.set_array(val_el[el]); ax.add_collection3d(pc)
    c = x.mean(0); r = (x.max(0) - x.min(0)).max()/2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_xlabel('X'); ax.set_ylabel('Y'); ax.set_zlabel('Z')
    plt.colorbar(pc, ax=ax, shrink=0.6, label=etichetta)
    return ax


def plot_residuo(storia, tol, ax=None):
    """residuo di Newton in scala logaritmica per ogni incremento e pendenza p = log r_(k+1) / log r_k (plot_residuo.m)"""
    ax = ax or plt.gca()
    colori = plt.cm.turbo(np.linspace(0, 1, len(storia)))
    for n, r in enumerate(storia):
        if len(r):
            ax.semilogy(range(len(r)), r, 'o-', color=colori[n], lw=1.2)
    ax.axhline(tol, color='k', ls='--'); ax.set_xlabel('iterazioni k'); ax.set_ylabel('|R| / |F|'); ax.grid(True)
    print('\n incr  p = log(r_k+1)/log(r_k)   (solo per r_k < 0.1)')
    for n, r in enumerate(storia):
        r = np.array(r); k = np.where(r[:-1] < 1e-1)[0]
        print(' %4d ' % (n + 1) + ''.join(' %5.2f' % v for v in np.log10(r[k + 1])/np.log10(r[k])))


# ------------------------------------------------------------------ riferimento 2D (Quad4 lineare, i tuoi codici)
def k_el_Q_4(info_el, bx, by, gp, gw, coord_el):
    """il tuo k_el_Q_4"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    C = np.array([[lam + 2*mu, lam, 0], [lam, lam + 2*mu, 0], [0, 0, mu]])
    xq = np.array([-1, 1, 1, -1.]); eq = np.array([-1, -1, 1, 1.])
    k = np.zeros((8, 8)); f = np.zeros(8)
    for xi in gp:
        for eta in gp:
            N = 0.25*(1 + xq*xi)*(1 + eq*eta)
            dN_dxi = 0.25*np.array([xq*(1 + eq*eta), eq*(1 + xq*xi)])
            J = dN_dxi @ coord_el; dN_dx = np.linalg.solve(J, dN_dxi)
            B = np.zeros((3, 8)); B[0, 0::2] = dN_dx[0]; B[1, 1::2] = dN_dx[1]
            B[2, 0::2] = dN_dx[1]; B[2, 1::2] = dN_dx[0]
            A = np.zeros((2, 8)); A[0, 0::2] = N; A[1, 1::2] = N
            gwt = np.linalg.det(J)
            k += B.T @ C @ B*gwt; f += A.T @ np.array([bx, by])*gwt
    return k, f


def soluzione_lineare_Q4(nodes, elements, materials, kc, bvol, loads, bc, gp, gw):
    """il tuo codice lineare Quad4 (carichi, vincoli, assemblaggio, molle, soluzione)"""
    nnod = nodes.shape[0]
    f = np.zeros(2*nnod)
    for r in loads:
        n = int(r[0]); f[2*n - 2:2*n] += r[1:3]
    K = np.zeros((2*nnod, 2*nnod))
    for i, el in enumerate(elements):
        ne = el[2:6].astype(int); g = np.array([[2*n - 2, 2*n - 1] for n in ne]).ravel()
        k, fe = k_el_Q_4(materials[int(el[1]) - 1, 1:3], bvol[i, 0], bvol[i, 1], gp, gw, nodes[ne - 1, 1:3])
        K[np.ix_(g, g)] += k; f[g] += fe
    for r in kc:
        n = int(r[0]); K[2*n - 2, 2*n - 2] += r[1]; K[2*n - 1, 2*n - 1] += r[2]
    gdl_v = []; u_v = []
    for r in bc:
        n = int(r[0])
        for c in range(2):
            if r[1 + c] == 1:
                gdl_v.append(2*n - 2 + c); u_v.append(r[3 + c])
    gdl_v = np.array(gdl_v); u_v = np.array(u_v); gdl_a = np.setdiff1d(np.arange(2*nnod), gdl_v)
    u = np.zeros(2*nnod); u[gdl_v] = u_v
    u[gdl_a] = np.linalg.solve(K[np.ix_(gdl_a, gdl_a)], f[gdl_a] - K[np.ix_(gdl_a, gdl_v)] @ u_v)
    return u


def k_el_Q4_NL(info_el, bx, by, gp, gw, coord_el, coord_el_def):
    """il tuo k_el_Q4_NL"""
    E, nu = info_el[0], info_el[1]
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    xq = np.array([-1, 1, 1, -1.]); eq = np.array([-1, -1, 1, 1.])
    k_el = np.zeros((8, 8)); t_el = np.zeros(8); f_el = np.zeros(8)
    for xi in gp:
        for eta in gp:
            N = 0.25*(1 + xq*xi)*(1 + eq*eta)
            dN_dxi = 0.25*np.array([xq*(1 + eq*eta), eq*(1 + xq*xi)])
            J = dN_dxi @ coord_el; detJ = np.linalg.det(J)
            dN_dX = np.linalg.solve(J, dN_dxi)
            F = coord_el_def.T @ dN_dX.T; detF = np.linalg.det(F)
            dN_dx = np.linalg.solve(F.T, dN_dX)
            sigma = mu/detF*(F @ F.T - np.eye(2)) + lam/detF*np.log(detF)*np.eye(2)
            lp = lam/detF; mp = (mu - lam*np.log(detF))/detF
            C = np.array([[lp + 2*mp, lp, 0], [lp, lp + 2*mp, 0], [0, 0, mp]])
            B = np.zeros((3, 8)); B[0, 0::2] = dN_dx[0]; B[1, 1::2] = dN_dx[1]
            B[2, 0::2] = dN_dx[1]; B[2, 1::2] = dN_dx[0]
            A = np.zeros((2, 8)); A[0, 0::2] = N; A[1, 1::2] = N
            G = dN_dx.T @ sigma @ dN_dx
            gwt = detJ; dv = detF*gwt
            k_el += B.T @ C @ B*dv + np.kron(G, np.eye(2))*dv
            t_el += B.T @ np.array([sigma[0, 0], sigma[1, 1], sigma[0, 1]])*dv
            f_el += A.T @ np.array([bx, by])*gwt
    return k_el, t_el, f_el


def forze_tangente_Quad4(x_gl, nodes, elements, materials, kc, bvol, gp, gw):
    """il tuo forze_tangente_Quad4"""
    nnod = nodes.shape[0]
    k_gl = np.zeros((2*nnod, 2*nnod)); t_gl = np.zeros(2*nnod); fv_gl = np.zeros(2*nnod)
    X_gl = nodes[:, 1:3].ravel(); x = x_gl.reshape(-1, 2)
    for i, el in enumerate(elements):
        ne = el[2:6].astype(int); g = np.array([[2*n - 2, 2*n - 1] for n in ne]).ravel()
        k, t, f = k_el_Q4_NL(materials[int(el[1]) - 1, 1:3], bvol[i, 0], bvol[i, 1], gp, gw, nodes[ne - 1, 1:3], x[ne - 1])
        k_gl[np.ix_(g, g)] += k; t_gl[g] += t; fv_gl[g] += f
    for r in kc:
        n = int(r[0]); g = [2*n - 2, 2*n - 1]
        t_gl[g] += r[1:3]*(x_gl[g] - X_gl[g]); k_gl[g, g] += r[1:3]
    return t_gl, k_gl, fv_gl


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
