# Controlli sulla faccia Quad4 in pressione follower (versione Python di Test_k_el_pressione.m)
import numpy as np
from funzioni_H8 import Gauss
from funzioni_pressione import k_el_pressione

gp, gw = Gauss(-1, 1, 2)
p = 7
x_f = np.array([[0, 0, 0], [1.2, 0.1, 0.2], [1.1, 0.9, -0.1], [-0.1, 1.0, 0.3]])

# 1. tangente esatta contro differenze finite
k_es, _ = k_el_pressione(p, gp, gw, x_f, 'esatta')
h = 1e-6; k_fd = np.zeros((12, 12))
for c in range(12):
    xp = x_f.ravel().copy(); xm = xp.copy(); xp[c] += h; xm[c] -= h
    k_fd[:, c] = -(k_el_pressione(p, gp, gw, xp.reshape(4, 3), 'esatta')[1]
                   - k_el_pressione(p, gp, gw, xm.reshape(4, 3), 'esatta')[1])/(2*h)
n = np.linalg.norm
print('1. |K_esatta - K_diff.finite|/|K| = %.1e' % (n(k_es - k_fd)/n(k_es)))

# 2. matrice del libro = parte simmetrica della esatta
k_s, _ = k_el_pressione(p, gp, gw, x_f, 'simm')
print('2. |K_simm - (K_esatta + K_esatta^T)/2|/|K| = %.1e,   |K_esatta - K_esatta^T|/|K| = %.2f'
      % (n(k_s - (k_es + k_es.T)/2)/n(k_es), n(k_es - k_es.T)/n(k_es)))

# 3. superficie chiusa: 6 facce di un esaedro distorto
X = np.array([[0, 0, 0], [1.1, 0.1, -0.1], [1.0, 1.2, 0.1], [-0.1, 0.9, 0], [0.1, -0.1, 1.0], [1.0, 0, 1.1],
              [1.2, 1.1, 0.9], [0, 1.0, 1.2]])
facce = np.array([[1, 4, 3, 2], [5, 6, 7, 8], [1, 2, 6, 5], [3, 4, 8, 7], [2, 3, 7, 6], [4, 1, 5, 8]]) - 1
K_es = np.zeros((24, 24)); K_s = np.zeros((24, 24)); F = np.zeros(24)
for nf in facce:
    g = (3*nf[:, None] + np.arange(3)).ravel()
    ke, ff = k_el_pressione(p, gp, gw, X[nf], 'esatta')
    K_es[np.ix_(g, g)] += ke; K_s[np.ix_(g, g)] += k_el_pressione(p, gp, gw, X[nf], 'simm')[0]; F[g] += ff
print('3. superficie chiusa: |K_esatta - K_simm| = %.1e,  |K_esatta - K_esatta^T| = %.1e,  |risultante| = %.1e'
      % (n(K_es - K_s), n(K_es - K_es.T), n(F.reshape(-1, 3).sum(0))))
