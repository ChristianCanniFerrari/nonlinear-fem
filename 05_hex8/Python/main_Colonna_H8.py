# Colonna in torsione con pressione follower (Bonet, Gil, Wood, par. 10.12.5)  (versione Python di main_Colonna_H8.m)
import os, time
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import leggi, Gauss, vincoli_H8, forze_tangente_H8, plot_deformata_H8, plot_residuo
from funzioni_pressione import pressione_H8

# 1. lettura dei dati
nome = 'Colonna_H8'
elements, nodes, bc, loads, materials, kc = leggi(nome)
press = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Es_' + nome, 'press_' + nome + '.txt'))
nel = elements.shape[0]; nnod = nodes.shape[0]                 # numero di elementi e di nodi
bvol = np.zeros((nel, 3))                                      # nessuna forza di volume

# 2. vincoli, punti di Gauss, nodi da seguire
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)                       # base incastrata
gp, gw = Gauss(-1, 1, 2)                                       # 2 punti di Gauss per direzione
X_gl = nodes[:, 1:4].ravel()                                   # posizioni iniziali
x_gl = X_gl.copy()                                             # posizioni attuali
trova = lambda P: np.where(np.all(np.abs(nodes[:, 1:4] - P) < 1e-9, axis=1))[0][0]   # nodo di coordinate P (da 0)
nodo = trova([1, 0.5, 6.5]); na = trova([1.5, 0, 7]); nb = trova([-1.5, 0, 7])

# 3. parametri
tipo = 'esatta'                                                # 'esatta' oppure 'simm' (libro)
lam_fin = 0.92                                                 # carico finale
istantanee = np.array([0.16, 0.32, 0.60, 0.92])                # istantanee della Fig. 10.11
dlam0 = 0.02; dlam_min = 1e-3                                  # incremento iniziale (massimo) e minimo
tol = 1e-9; maxit = 15                                         # tolleranza e massimo numero di iterazioni

# 4. Newton-Raphson con incremento dimezzato se non converge
lam = 0.0; dlam = dlam0; rot = 0.0; ang0 = 0.0
out = []; storia = []; deformate = []
t0 = time.time()
print(' lambda  iter      u_x      |F|    giri')
while lam < lam_fin - 1e-12:
    prossima = istantanee[istantanee > lam + 1e-12]            # istantanee ancora da raggiungere
    dl = min([dlam, lam_fin - lam] + list(prossima[:1] - lam)) # incremento che non scavalca la prossima
    lam_n = lam + dl
    x_n = x_gl.copy(); res = []
    for k in range(maxit):
        t_gl, k_gl, _ = forze_tangente_H8(x_n, nodes, elements, materials, kc, bvol, gp, gw)   # K_c + K_sigma
        fp_gl, kp_gl = pressione_H8(x_n, press, nnod, gp, gw, lam_n, tipo)                    # forze e K_p
        R = t_gl - fp_gl                                       # residuo R = T - F
        res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(fp_gl[gdl_a]))
        if res[-1] < tol or np.isnan(res[-1]):
            break
        K = (k_gl + kp_gl).tocsc()                             # K = K_c + K_sigma + K_p
        x_n[gdl_a] -= spla.spsolve(K[gdl_a][:, gdl_a], R[gdl_a])   # correzione di Newton
    if res[-1] < tol:                                          # incremento converso
        lam = lam_n; x_gl = x_n; storia.append(res)
        x = x_gl.reshape(-1, 3); d = x[na] - x[nb]             # asse attuale della trave
        ang = np.arctan2(d[1], d[0])
        rot += (ang - ang0 + np.pi) % (2*np.pi) - np.pi; ang0 = ang   # rotazione cumulata
        ux = x[nodo, 0] - nodes[nodo, 1]; Fn = np.linalg.norm(fp_gl[3*nodo:3*nodo + 3])
        out.append([lam, ux, Fn, -rot/(2*np.pi), len(res) - 1])
        print(' %6.3f  %4d  %8.4f  %7.4f  %6.2f' % (lam, len(res) - 1, ux, Fn, -rot/(2*np.pi)), flush=True)
        if np.any(np.abs(lam - istantanee) < 1e-9):
            deformate.append(x_gl.copy())                      # salva l'istantanea
        if len(res) - 1 <= 5:
            dlam = min(2*dlam, dlam0)                          # si riallunga il passo
    else:                                                      # nessuna convergenza: meta' incremento
        dlam = dl/2
        print(' lambda = %.4f: nessuna convergenza, incremento -> %.4f' % (lam_n, dlam), flush=True)
        if dlam < dlam_min:
            print(' incremento troppo piccolo: ci si ferma a lambda = %.4f' % lam); break
print('tempo %.0f s' % (time.time() - t0))
out = np.array(out)

# 5. grafici
plt.figure('Fig. 10.12')
plt.plot(out[:, 2], out[:, 1], 'o-', ms=3); plt.grid(True)
plt.xlabel('norma della forza nodale equivalente |F|'); plt.ylabel('spostamento $u_x$'); plt.title('Nodo [1, 0.5, 6.5]')
plt.show()

plt.figure('Rotazione della trave')
plt.plot(out[:, 0], out[:, 3], 'o-', ms=3); plt.grid(True); plt.xlabel(r'$\lambda$'); plt.ylabel('giri della trave')
plt.show()

fig = plt.figure('Fig. 10.11', figsize=(14, 5))
for j, xd in enumerate(deformate):
    ax = fig.add_subplot(1, len(deformate), j + 1, projection='3d')
    plot_deformata_H8(nodes, elements, xd - X_gl, 1, ax); ax.set_title(r'$\lambda$ = %.2f' % istantanee[j])
plt.show()

plt.figure('Residuo di Newton')
plot_residuo(storia, tol)
plt.show()
