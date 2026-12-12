# Controllo della tangente del Hex8 elastoplastico contro le differenze finite (versione Python di Test_k_el_H8_EP.m)
import numpy as np
from funzioni_H8 import Gauss
from funzioni_H8_EP import k_el_H8_EP

gp, gw = Gauss(-1, 1, 2)                                     # 2 punti di Gauss per direzione

X = np.array([[0, 0, 0], [2.2, 0.1, -0.1], [2.0, 1.3, 0.2], [-0.2, 1.1, 0],
              [0.1, -0.2, 0.9], [2.1, 0, 1.2], [2.3, 1.4, 1.0], [0, 1.2, 1.1]])     # esaedro distorto
U = np.array([[0.3, -0.5, 0.2], [0.8, 0.1, -0.4], [-0.2, 0.6, 0.3], [0.5, 0.2, -0.7],
              [-0.6, 0.4, 0.1], [0.2, -0.3, 0.9], [0.7, 0.5, 0.2], [-0.4, -0.1, 0.6]])   # forma dello spostamento
x1 = X + 0.10*U                                              # configurazione del passo n
x2 = X + 0.15*U                                              # configurazione del passo n + 1

invCp0 = np.tile(np.eye(3), (8, 1, 1)); ep0 = np.zeros(8)    # stato iniziale (materiale vergine)
h = 1e-6                                                     # passo delle differenze finite

for ty0, nome in [(1e9, 'elastico'), (20.0, 'plastico')]:
    info_el = [1000, 0.3, ty0, 50]                           # [E, nu, ty0, H]
    # passo n: si arriva in x1 e si prende lo stato aggiornato (come a convergenza nel main)
    _, _, _, invCp1, ep1 = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, x1, invCp0, ep0)
    # passo n + 1: tangente in x2 con lo stato del passo n fissato
    k, t, _, _, ep2 = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, x2, invCp1, ep1)
    k_fd = np.zeros((24, 24))                                # tangente per differenze finite
    for c in range(24):
        xp = x2.ravel().copy(); xm = x2.ravel().copy()       # x + h e x - h nel gdl c
        xp[c] += h; xm[c] -= h
        tp = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, xp.reshape(-1, 3), invCp1, ep1)[1]   # forze interne in x + h
        tm = k_el_H8_EP(info_el, 0, 0, 0, gp, gw, X, xm.reshape(-1, 3), invCp1, ep1)[1]   # forze interne in x - h
        k_fd[:, c] = (tp - tm)/(2*h)                         # colonna c della derivata
    print('%s: punti plastici nel passo n+1 = %d/8,  |K - K_diff.finite|/|K| = %.1e,  |K - K^T|/|K| = %.1e'
          % (nome, np.sum(ep2 > ep1), np.linalg.norm(k - k_fd)/np.linalg.norm(k), np.linalg.norm(k - k.T)/np.linalg.norm(k)))
