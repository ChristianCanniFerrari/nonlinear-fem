# Passo 1: controlli sull'elemento Hex8 lineare (versione Python di Test_k_el_H8.m)
import numpy as np
from funzioni_H8 import Gauss, k_el_H8, estrudi_Q4

gp, gw = Gauss(-1, 1, 2)
E, nu = 1000, 0.3
info_el = [E, nu]
lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
C = lam*np.block([[np.ones((3, 3)), np.zeros((3, 3))], [np.zeros((3, 6))]]) + mu*np.diag([2, 2, 2, 1, 1, 1.])

# due elementi: cubo unitario e esaedro distorto (nodi nell'ordine della Figura 1)
cubo = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                 [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1.]])
distorto = np.array([[0, 0, 0], [2.2, 0.1, -0.1], [2.0, 1.3, 0.2], [-0.2, 1.1, 0],
                     [0.1, -0.2, 0.9], [2.1, 0, 1.2], [2.3, 1.4, 1.0], [0, 1.2, 1.1]])

for nome, coord_el in [('cubo unitario', cubo), ('esaedro distorto', distorto)]:
    print('=== %s' % nome)
    X = coord_el

    # a) volume: con b = (1, 0, 0) la somma delle forze in x e' l'integrale di 1 sul volume
    k_el, f_el = k_el_H8(info_el, 1, 0, 0, gp, gw, coord_el)
    print('a) volume = %.6f' % f_el[0::3].sum())

    # b) simmetria
    print('b) simmetria: |K - K^T|/|K| = %.1e' % (np.linalg.norm(k_el - k_el.T)/np.linalg.norm(k_el)))

    # c) autovalori nulli = moti rigidi
    ev = np.sort(np.abs(np.linalg.eigvalsh(k_el)))
    print('c) autovalori nulli: %d   (i primi 7: %s)' % (np.sum(ev < 1e-10*ev[-1]), np.array2string(ev[:7], precision=2)))

    # d) moti rigidi: 3 traslazioni e 3 rotazioni infinitesime u = W X, W antisimmetrica
    u_t = [np.tile(np.eye(3)[i], 8) for i in range(3)]
    W = [np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0.]]),       # attorno a z
         np.array([[0, 0, 1], [0, 0, 0], [-1, 0, 0.]]),       # attorno a y
         np.array([[0, 0, 0], [0, 0, -1], [0, 1, 0.]])]       # attorno a x
    u_r = [(X @ Wi.T).ravel() for Wi in W]
    print('d) |K u| per i 6 moti rigidi: %s' % np.array2string(np.array([np.linalg.norm(k_el @ u) for u in u_t + u_r]), precision=1))

    # e) deformazione costante: u = G X  ->  u^T K u = eps^T C eps * V
    G = np.array([[1, 2, 0.5], [-0.3, 0.7, 1.1], [0.4, -0.8, 0.2]])*1e-3
    u = (X @ G.T).ravel()
    eps = np.array([G[0, 0], G[1, 1], G[2, 2], G[0, 1] + G[1, 0], G[0, 2] + G[2, 0], G[1, 2] + G[2, 1]])
    V = f_el[0::3].sum()
    print('e) deformazione costante: u^T K u = %.10e,  eps^T C eps V = %.10e' % (u @ k_el @ u, eps @ C @ eps*V))
    print()


# f) confronto con il Quad4 in deformazione piana: un Quad4 estruso con spessore t,
#    spostamenti uguali sulle due facce e u_z = 0  ->  T^T K_H8 T = t K_Q4
def k_el_Q_4(info_el, gp, gw, coord_el):
    """il tuo k_el_Q_4 (senza forze di volume)"""
    E, nu = info_el
    lam = E*nu/((1 + nu)*(1 - 2*nu)); mu = E/(2*(1 + nu))
    C2 = np.array([[lam + 2*mu, lam, 0], [lam, lam + 2*mu, 0], [0, 0, mu]])
    xq = np.array([-1, 1, 1, -1.]); eq = np.array([-1, -1, 1, 1.])
    k = np.zeros((8, 8))
    for xi in gp:
        for eta in gp:
            dN_dxi = 0.25*np.array([xq*(1 + eq*eta), eq*(1 + xq*xi)])
            J = dN_dxi @ coord_el; dN_dx = np.linalg.solve(J, dN_dxi)
            B = np.zeros((3, 8)); B[0, 0::2] = dN_dx[0]; B[1, 1::2] = dN_dx[1]
            B[2, 0::2] = dN_dx[1]; B[2, 1::2] = dN_dx[0]
            k += B.T @ C2 @ B*np.linalg.det(J)
    return k

nodes2 = np.array([[1, 0, 0], [2, 2.2, 0.1], [3, 2.0, 1.3], [4, -0.2, 1.1]])
elements2 = np.array([[1, 1, 1, 2, 3, 4]])
t = 0.3
nodes3, elements3 = estrudi_Q4(nodes2, elements2, t)
k_Q4 = k_el_Q_4(info_el, gp, gw, nodes2[:, 1:3])
k_H8, _ = k_el_H8(info_el, 0, 0, 0, gp, gw, nodes3[elements3[0, 2:10].astype(int) - 1, 1:4])
T = np.zeros((24, 8))                    # u_H8 = T u_Q4
for a in range(4):
    for c in range(2):
        T[3*a + c, 2*a + c] = 1          # nodo a sulla faccia Z = 0
        T[3*(a + 4) + c, 2*a + c] = 1    # nodo a + 4 sulla faccia Z = t
print('f) Quad4 estruso: |T^T K_H8 T - t K_Q4| / |t K_Q4| = %.1e' % (np.linalg.norm(T.T @ k_H8 @ T - t*k_Q4)/np.linalg.norm(t*k_Q4)))
