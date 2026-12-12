# Passo 3: controlli sull'elemento Hex8 a deformazioni finite (versione Python di Test_k_el_H8_NL.m)
import numpy as np
from funzioni_H8 import Gauss, k_el_H8, k_el_H8_NL

gp, gw = Gauss(-1, 1, 2)
info_el = [1000, 0.3]

X = np.array([[0, 0, 0], [2.2, 0.1, -0.1], [2.0, 1.3, 0.2], [-0.2, 1.1, 0],
              [0.1, -0.2, 0.9], [2.1, 0, 1.2], [2.3, 1.4, 1.0], [0, 1.2, 1.1]])     # esaedro distorto del passo 1

# 1. configurazione iniziale: tangente = rigidezza lineare, forze interne nulle
k_lin, _ = k_el_H8(info_el, 0, 0, 0, gp, gw, X)
k0, t0, _ = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, X)
print('1. x = X:  |K - K_lin|/|K_lin| = %.1e,   max|T| = %.1e' % (np.linalg.norm(k0 - k_lin)/np.linalg.norm(k_lin), np.abs(t0).max()))

# 2. rotazione rigida finita (Rodrigues, 60 gradi attorno all'asse n) piu' traslazione
th = np.pi/3; n = np.array([1, 2, 3.])/np.sqrt(14)
nx = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
Q = np.eye(3) + np.sin(th)*nx + (1 - np.cos(th))*nx @ nx
x = X @ Q.T + np.array([1, -2, 0.5])
_, t_rot, _ = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, x)
u = (x - X).ravel()
print('2. rotazione rigida di 60 gradi:  max|T| = %.1e   (il lineare darebbe max|K u| = %.1f)' % (np.abs(t_rot).max(), np.abs(k_lin @ u).max()))

# 3. configurazione deformata qualsiasi: tangente analitica contro differenze finite
x = X + 0.15*np.array([[0.3, -0.5, 0.2], [0.8, 0.1, -0.4], [-0.2, 0.6, 0.3], [0.5, 0.2, -0.7],
                       [-0.6, 0.4, 0.1], [0.2, -0.3, 0.9], [0.7, 0.5, 0.2], [-0.4, -0.1, 0.6]])
k, t, _ = k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, x)
h = 1e-6; k_fd = np.zeros((24, 24))
for c in range(24):
    xp = x.ravel().copy(); xm = x.ravel().copy(); xp[c] += h; xm[c] -= h
    k_fd[:, c] = (k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, xp.reshape(8, 3))[1]
                  - k_el_H8_NL(info_el, 0, 0, 0, gp, gw, X, xm.reshape(8, 3))[1])/(2*h)
print('3. deformata qualsiasi:  |K - K_diff.finite|/|K| = %.1e,   |K - K^T|/|K| = %.1e'
      % (np.linalg.norm(k - k_fd)/np.linalg.norm(k), np.linalg.norm(k - k.T)/np.linalg.norm(k)))
