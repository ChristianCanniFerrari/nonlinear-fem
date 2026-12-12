# Esercizio 14 - Telaio a L reticolare (slide, Bonet par. 3.7.2): arc-length
import numpy as np
import matplotlib.pyplot as plt
from funzioni_fem import leggi, carichi, vincoli, forze_tangente, plot_deformata

# %% 1. Lettura dei dati
nome = 'Telaio'
nodes, elements, bc, loads = leggi(nome)    # file in dati/Telaio
ndim = nodes.shape[1] - 1                   # dimensione del problema
nnod = nodes.shape[0]                       # numero di nodi

# %% 2. Carichi, vincoli e configurazione iniziale
f_gl = carichi(loads, ndim, nnod)           # F = lam*100 N verso il basso
gdl_a, gdl_v, u_v = vincoli(bc, ndim, nnod) # gdl liberi e vincolati (da 0)
X_gl = nodes[:, 1:].ravel().copy()
x_gl = X_gl.copy()                          # configurazione iniziale
x_gl[gdl_v] = X_gl[gdl_v] + u_v             # spostamenti imposti
Lt = nodes[:, 1].max() - nodes[:, 1].min()  # luce del telaio
gdlF = ndim*int(loads[0, 0]) - 1            # gdl verticale del nodo caricato
ds = 0.1;  nmax = 2000;  tol = 1e-7;  Fstop = 800.0
nF = np.linalg.norm(f_gl);  c = nF/Lt;  s = ds*nF   # scale del vincolo
Kaa = lambda K: K[np.ix_(gdl_a, gdl_a)]
na = len(gdl_a)

# %% 3. Arc-length
lam = 0.0                                   # fattore di carico nullo
dup = np.zeros(na);  dlp = 1.0              # passo precedente fittizio
xs = [x_gl.copy()]                          # configurazioni convergenti
out = [(0.0, 0.0)]                          # v [mm],  F [N]
print('passo    F [N]    |R_E|/s  |  |R_arco|/s^2')
for n in range(1, nmax + 1):
    x_n = x_gl[gdl_a].copy();  lam_n = lam  # centro della sfera
    _, k_gl = forze_tangente(x_gl, X_gl, elements, ndim)
    # 1. predittore tangente, lunghezza s
    tu = np.linalg.solve(Kaa(k_gl), f_gl[gdl_a]);  tl = 1.0
    sc = s/np.hypot(c*np.linalg.norm(tu), nF*tl)
    tu = sc*tu;  tl = sc*tl
    if c**2*(tu @ dup) + nF**2*tl*dlp < 0:  # 2. verso
        tu = -tu;  tl = -tl
    x_gl[gdl_a] = x_n + tu;  lam = lam_n + tl   # punto predetto
    # %% 4. Correttore di Newton
    rE, rA = [], []                         # storia dei residui
    for k in range(1, 31):
        t_gl, k_gl = forze_tangente(x_gl, X_gl, elements, ndim)
        du = x_gl[gdl_a] - x_n
        R = np.r_[t_gl[gdl_a] - lam*f_gl[gdl_a],     # residuo (n+1)
                  c**2*(du @ du) + nF**2*(lam - lam_n)**2 - s**2]
        rE.append(np.linalg.norm(R[:-1])/s)
        rA.append(abs(R[-1])/s**2)
        if rE[-1] < tol and rA[-1] < tol:   # convergenza
            break
        J = np.zeros((na + 1, na + 1))      # jacobiano orlato
        J[:-1, :-1] = Kaa(k_gl);  J[:-1, -1] = -f_gl[gdl_a]
        J[-1, :-1] = 2*c**2*du;   J[-1, -1] = 2*nF**2*(lam - lam_n)
        dy = -np.linalg.solve(J, R)         # passo di Newton
        x_gl[gdl_a] += dy[:-1]
        lam += dy[-1]
    if n <= 3 or n % 20 == 0 or k > 4:      # stampa alcuni passi
        print(f'{n:4d}  {-lam*f_gl[gdlF]:+9.2f}   E:' + ''.join(f' {r:.0e}' for r in rE)
              + '   | arco:' + ''.join(f' {r:.0e}' for r in rA))
    if rE[-1] >= tol or rA[-1] >= tol:
        print(f'   -> nessuna convergenza al passo {n}')
        break
    dup = x_gl[gdl_a] - x_n;  dlp = lam - lam_n     # memoria del passo
    xs.append(x_gl.copy())
    out.append((X_gl[gdlF] - x_gl[gdlF], -lam*f_gl[gdlF]))
    if out[-1][1] > Fstop:                  # fine percorso
        break

# %% 5. Punti notevoli, percorso e deformate
out = np.array(out)
v = out[:, 0]                               # abbassamento sotto il carico
F = out[:, 1]                               # forza verso il basso
i1 = np.argmax(np.diff(F) < 0)              # primo massimo di F
i2 = np.argmax(np.diff(v) < 0)              # primo massimo di v
i3 = np.argmin(F)                           # minimo di F
ip = [i1, i2, i3, len(F) - 1]
nomi = ['punto limite (max F)', 'inizio snap-back (max v)', 'minimo di F', 'fine']
print(f'{n} passi\n' + '%-28s %9s %9s' % ('punto', 'v [mm]', 'F [N]'))
for nm, i in zip(nomi, ip):
    print('%-28s %9.2f %9.1f' % (nm, v[i], F[i]))
plt.figure()
plt.plot(v, F, '-', lw=2)
plt.plot(v[ip], F[ip], 'o', ms=5);  plt.grid(True)
plt.xlabel('abbassamento sotto il carico [mm]');  plt.ylabel('$F$ [N]')
plt.show()
fig, ax = plt.subplots(2, 2, figsize=(9, 7.5))
for j in range(4):
    plot_deformata(nodes, elements, xs[ip[j]] - X_gl, 1, ax=ax.flat[j])
    ax.flat[j].set_title(nomi[j])
plt.show()
