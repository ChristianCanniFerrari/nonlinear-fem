# Esercizio 13 - Mensola a traliccio con carico assiale (slide): arc-length
import numpy as np
import matplotlib.pyplot as plt
from funzioni_fem import leggi, carichi, vincoli, forze_tangente

# %% 1. Lettura dei dati
nome = 'Mensola_assiale'
nodes, elements, bc, loads = leggi(nome)    # file in dati/Mensola_assiale
ndim = nodes.shape[1] - 1                   # dimensione del problema
nnod = nodes.shape[0]                       # numero di nodi
nload = loads[:, 0].astype(int)             # nodi caricati

# %% 2. Carichi, vincoli e parametri
f_ax = carichi(loads, ndim, nnod)           # compressione: P = lam*Pcr
f_tr = np.zeros(ndim*nnod)
f_tr[ndim*nload - 1] = np.abs(loads[:, 1])  # forza trasversale (verso +y)
gdl_a, gdl_v, u_v = vincoli(bc, ndim, nnod) # gdl liberi e vincolati (da 0)
X_gl = nodes[:, 1:].ravel().copy()
Lt = nodes[:, 1].max() - nodes[:, 1].min()  # lunghezza della trave
imperf = [0.01, 0.001]                      # imperfezione: e*P trasversale
ds = 0.04;  nmax = 1000;  tol = 1e-7
Kaa = lambda K: K[np.ix_(gdl_a, gdl_a)]
na = len(gdl_a)
for e in imperf:
    f_gl = f_ax + e*f_tr                    # carico di riferimento
    nF = np.linalg.norm(f_gl);  c = nF/Lt;  s = ds*nF  # scale del vincolo
    x_gl = X_gl.copy()                      # configurazione iniziale
    x_gl[gdl_v] = X_gl[gdl_v] + u_v         # spostamenti imposti
    # %% 3. Arc-length
    lam = 0.0                               # fattore di carico nullo
    dup = np.zeros(na);  dlp = 1.0          # passo precedente fittizio
    out = [(0.0, 0.0)]                      # v/L,  P/Pcr
    print(f'imperfezione {e:.3f}\npasso   P/Pcr    |R_E|/s  |  |R_arco|/s^2')
    for n in range(1, nmax + 1):
        x_n = x_gl[gdl_a].copy();  lam_n = lam  # centro della sfera
        _, k_gl = forze_tangente(x_gl, X_gl, elements, ndim)
        tu = np.linalg.solve(Kaa(k_gl), f_gl[gdl_a]);  tl = 1.0  # 1. predittore
        sc = s/np.hypot(c*np.linalg.norm(tu), nF*tl)  #    lunghezza s
        tu = sc*tu;  tl = sc*tl
        if c**2*(tu @ dup) + nF**2*tl*dlp < 0:  # 2. verso
            tu = -tu;  tl = -tl
        x_gl[gdl_a] = x_n + tu;  lam = lam_n + tl  # punto predetto
        # %% 4. Correttore di Newton
        rE, rA = [], []                     # storia dei residui
        for k in range(1, 31):
            t_gl, k_gl = forze_tangente(x_gl, X_gl, elements, ndim)
            du = x_gl[gdl_a] - x_n
            R = np.r_[t_gl[gdl_a] - lam*f_gl[gdl_a],  # residuo (n+1)
                      c**2*(du @ du) + nF**2*(lam - lam_n)**2 - s**2]
            rE.append(np.linalg.norm(R[:-1])/s)
            rA.append(abs(R[-1])/s**2)
            if rE[-1] < tol and rA[-1] < tol:  # convergenza
                break
            J = np.zeros((na + 1, na + 1))  # jacobiano orlato
            J[:-1, :-1] = Kaa(k_gl);  J[:-1, -1] = -f_gl[gdl_a]
            J[-1, :-1] = 2*c**2*du;   J[-1, -1] = 2*nF**2*(lam - lam_n)
            dy = -np.linalg.solve(J, R)     # passo di Newton
            x_gl[gdl_a] += dy[:-1]
            lam += dy[-1]
        if n <= 3 or n % 20 == 0 or k > 4:  # stampa alcuni passi
            print(f'{n:4d}   {lam:7.3f}   E:' + ''.join(f' {r:.0e}' for r in rE)
                  + '   | arco:' + ''.join(f' {r:.0e}' for r in rA))
        if rE[-1] >= tol or rA[-1] >= tol:
            print(f'   -> nessuna convergenza al passo {n}')
            break
        dup = x_gl[gdl_a] - x_n;  dlp = lam - lam_n  # memoria del passo
        # spostamento trasversale della punta
        v = (x_gl[ndim*nload - 1] - X_gl[ndim*nload - 1]).mean()
        out.append((v/Lt, lam))
        if v/Lt > 0.8:                      # fine percorso
            break
    # %% 5. Tabella e grafico
    out = np.array(out)
    print(f'imperfezione {e:.3f}: {n} passi\n   v/L     P/Pcr')
    for vv in [0.05, 0.1, 0.2, 0.4, 0.6, 0.72]:
        i = np.argmin(abs(out[:, 0] - vv))  # punto piu' vicino
        print(f'{out[i, 0]:7.3f}   {out[i, 1]:9.4f}')
    plt.plot(out[:, 0], out[:, 1], lw=2, label=f'imperfezione {e:g}')
plt.grid(True);  plt.xlabel('$v/L$');  plt.ylabel('$P/P_{cr}$')
plt.legend()
plt.show()
