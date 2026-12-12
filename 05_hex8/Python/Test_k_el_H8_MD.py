# Controlli sull'elemento Hex8 quasi incomprimibile, standard e mean dilatation (versione Python di Test_k_el_H8_MD.m)
import numpy as np
from funzioni_H8 import Gauss, k_el_H8
from funzioni_H8_MD import k_el_H8_MD

gp, gw = Gauss(-1, 1, 2)

X = np.array([[0, 0, 0], [2.2, 0.1, -0.1], [2.0, 1.3, 0.2], [-0.2, 1.1, 0],
              [0.1, -0.2, 0.9], [2.1, 0, 1.2], [2.3, 1.4, 1.0], [0, 1.2, 1.1]])     # esaedro distorto del passo 1
x = X + 0.15*np.array([[0.3, -0.5, 0.2], [0.8, 0.1, -0.4], [-0.2, 0.6, 0.3], [0.5, 0.2, -0.7],
                       [-0.6, 0.4, 0.1], [0.2, -0.3, 0.9], [0.7, 0.5, 0.2], [-0.4, -0.1, 0.6]])  # deformata del passo 3

# 1. configurazione iniziale: lo standard coincide con il Hex8 lineare (lambda = kappa - 2 mu/3)
info_el = [1000, 0.3]
k_lin, _ = k_el_H8(info_el, 0, 0, 0, gp, gw, X)
k0, t0, _, _ = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, X, 0)
print('1. x = X, standard:  |K - K_lin|/|K_lin| = %.1e,   max|T| = %.1e' % (np.linalg.norm(k0 - k_lin)/np.linalg.norm(k_lin), np.abs(t0).max()))

# 2. tangente analitica contro differenze finite, per i due elementi
h = 1e-6
for md in [0, 1]:
    k, t, _, p = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, x, md)
    k_fd = np.zeros((24, 24))
    for c in range(24):
        xp = x.ravel().copy(); xm = x.ravel().copy()
        xp[c] += h; xm[c] -= h
        _, tp, _, _ = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, xp.reshape(-1, 3), md)
        _, tm, _, _ = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, xm.reshape(-1, 3), md)
        k_fd[:, c] = (tp - tm)/(2*h)
    print('2. md = %d:  |K - K_diff.finite|/|K| = %.1e,   |K - K^T|/|K| = %.1e,   p_el = %.2f'
          % (md, np.linalg.norm(k - k_fd)/np.linalg.norm(k), np.linalg.norm(k - k.T)/np.linalg.norm(k), p))

# 3. quasi incomprimibile: quante rigidezze "dell'ordine di kappa" ha l'elemento in x = X
info_el = [1000, 0.4999]
for md in [0, 1]:
    k, _, _, _ = k_el_H8_MD(info_el, 0, 0, 0, gp, gw, X, X, md)
    lam = np.linalg.eigvalsh(k)
    mu = info_el[0]/(2*(1 + info_el[1]))
    print('3. md = %d, nu = 0.4999:  autovalori nulli = %d,   autovalori > 100 mu = %d'
          % (md, np.sum(np.abs(lam) < 1e-8*lam.max()), np.sum(lam > 100*mu)))
