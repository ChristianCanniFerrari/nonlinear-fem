# Trazione uniassiale elastoplastica con il Hex8 mean dilatation: carico, scarico e snervamento in compressione
# (versione Python di main_Trazione_H8_EP.m)
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse.linalg as spla
from funzioni_H8 import leggi, Gauss, carichi_H8, vincoli_H8, plot_deformata_H8, plot_residuo
from funzioni_H8_EP import forze_tangente_H8_EP


def trazione_esatta(eps_v, E, ty0, H):
    """soluzione esatta: return mapping dell'asta (Box 3.1) applicato a eps = ln(lambda_1)"""
    tau = np.zeros(len(eps_v)); epb = np.zeros(len(eps_v))     # tensioni e deformazione plastica equivalente
    ep_p = 0.0; ep_b = 0.0                                     # deformazione plastica e accumulata
    for n, e in enumerate(eps_v):
        t_tr = E*(e - ep_p)                                    # tensione di prova
        f = abs(t_tr) - (ty0 + H*ep_b)                         # funzione di snervamento di prova
        dg = max(f, 0)/(E + H)                                 # moltiplicatore plastico (0 se elastico)
        ep_p += dg*np.sign(t_tr)                               # aggiorna la deformazione plastica
        ep_b += dg                                             # aggiorna la deformazione plastica accumulata
        tau[n] = t_tr - E*dg*np.sign(t_tr)                     # tensione corretta
        epb[n] = ep_b
    return tau, epb


# 1. lettura dei dati
elements, nodes, bc, loads, materials, kc = leggi('Trazione_H8_EP')
nel = elements.shape[0]; nnod = nodes.shape[0]                 # numero di elementi e di nodi
bvol = np.zeros((nel, 3))                                      # nessuna forza di volume
E, ty0, H = materials[0, 1], materials[0, 3], materials[0, 4]  # modulo di Young, snervamento, incrudimento

# 2. carichi, vincoli, punti di Gauss, stato iniziale
f_gl = carichi_H8(loads, nnod)                                 # carichi nodali (nulli)
gdl_a, gdl_v, u_v = vincoli_H8(bc, nnod)                       # gdl liberi, vincolati e spostamenti imposti
gp, gw = Gauss(-1, 1, 2)                                       # 2 punti di Gauss per direzione
X_gl = nodes[:, 1:4].ravel()                                   # posizioni iniziali
x_gl = X_gl.copy()                                             # posizioni attuali

invCp_gl = np.tile(np.eye(3), (nel, 8, 1, 1))                  # C_p^-1 = I in tutti i punti di Gauss (materiale vergine)
ep_gl = np.zeros((nel, 8))                                     # deformazione plastica equivalente nulla

gdl_dx = 3*np.where(np.abs(nodes[:, 1] - 1) < 1e-9)[0]         # gdl u_x dei nodi della faccia X = 1 (per la reazione)

# 3. storia di carico: ln(lambda_1) imposto sulla faccia X = 1
eps_v = np.r_[np.arange(1, 16)*0.02, 0.30 - np.arange(1, 11)*0.02]   # carico fino a 0.30, poi scarico fino a 0.10
nincr = len(eps_v)                                             # numero di incrementi
tol = 1e-10; maxit = 30                                        # tolleranza e massimo numero di iterazioni
tau_fe = np.zeros(nincr); ep_fe = np.zeros(nincr)              # tau_11 e deformazione plastica calcolate
storia = []                                                    # residui di ogni incremento

# 4. Newton-Raphson (Box 3.2): lo stato si aggiorna solo a convergenza
for n in range(nincr):
    x_gl[gdl_v] = X_gl[gdl_v] + (np.exp(eps_v[n]) - 1)*u_v     # u_x = lambda_1 - 1 sulla faccia X = 1, 0 sulle altre
    res = []                                                   # residui delle iterazioni
    for k in range(maxit):
        t_gl, k_gl, fv_gl, invCp_n, ep_n = forze_tangente_H8_EP(x_gl, nodes, elements, materials, kc, bvol,
                                                                 gp, gw, invCp_gl, ep_gl)    # sempre con lo stato del passo n
        R = t_gl - (f_gl + fv_gl)                              # residuo
        res.append(np.linalg.norm(R[gdl_a])/np.linalg.norm(np.r_[f_gl[gdl_a] + fv_gl[gdl_a], t_gl[gdl_v]]))   # relativo
        if res[-1] < tol:
            break                                              # incremento converso
        x_gl[gdl_a] -= spla.spsolve(k_gl[gdl_a][:, gdl_a], R[gdl_a])   # correzione di Newton
    invCp_gl = invCp_n; ep_gl = ep_n                           # a convergenza lo stato aggiornato diventa quello del passo n + 1
    storia.append(res)                                         # salva i residui
    tau_fe[n] = np.exp(eps_v[n])*t_gl[gdl_dx].sum()            # tau_11 = J sigma_11 = lambda_1 * forza / area iniziale (= 1)
    ep_fe[n] = ep_gl.mean()                                    # deformazione plastica equivalente media

# 5. soluzione esatta e tabella
tau_es, ep_es = trazione_esatta(eps_v, E, ty0, H)
print('\n incr   ln(lam1)   tau11 Hex8   tau11 esatto   ep Hex8    ep esatto   iter')
for n in range(nincr):
    print(' %4d   %7.3f   %10.5f   %10.5f   %9.6f   %9.6f   %3d'
          % (n + 1, eps_v[n], tau_fe[n], tau_es[n], ep_fe[n], ep_es[n], len(storia[n]) - 1))
print('\n ep finale: da %.6f a %.6f nei %d punti di Gauss (esatto %.6f)' % (ep_gl.min(), ep_gl.max(), ep_gl.size, ep_es[-1]))

# 6. grafici
plt.figure('Curva tensione-deformazione')
plt.plot(np.r_[0, eps_v], np.r_[0, tau_es], 'k-', lw=1.5, label='esatta (asta, Box 3.1)')
plt.plot(np.r_[0, eps_v], np.r_[0, tau_fe], 'o', label='Hex8 elastoplastico')
plt.grid(True); plt.xlabel(r'$\epsilon = \ln\lambda_1$'); plt.ylabel(r'$\tau_{11}$'); plt.legend(loc='center left')
plt.title(r'Trazione uniassiale: E = %g, $\tau_{y0}$ = %g, H = %g' % (E, ty0, H))
plt.show()

fig = plt.figure('Deformata')
plot_deformata_H8(nodes, elements, x_gl - X_gl, 1, fig.add_subplot(projection='3d'))   # configurazione finale
plt.title('Configurazione finale')
plt.show()

plt.figure('Residuo di Newton')
plot_residuo(storia, tol)                                      # convergenza di Newton
plt.show()
