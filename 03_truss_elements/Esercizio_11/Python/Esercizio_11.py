# Esercizio 11 - Asta inclinata (Truss element, slide): arc-length
import numpy as np
import matplotlib.pyplot as plt

# %% Dati
d = 100.0;     Y = 100.0                # [mm]
E = 210000.0;  A = 1.0                  # [N/mm^2], [mm^2]
L = np.hypot(d, Y);   V = A*L;   EA = E*A
Fb = -0.01*EA                           # F = lambda*Fb
c = EA/L                                # scala degli spostamenti
s = 0.01*EA                             # lunghezza d'arco
tol = 1e-9;    nmax = 2000


def asta(y):
    """forza verticale e rigidezza del nodo 2"""
    l = np.hypot(d, y)                  # lunghezza attuale
    epsl = np.log(l/L)                  # deformazione logaritmica
    tau = E*epsl                        # tensione di Kirchhoff
    T = tau*V/l                         # sforzo normale
    k = V/l**2*(E - 2*tau)              # coefficiente della rigidezza
    n2 = y/l                            # componente verticale del versore
    return T*n2, k*n2**2 + T/l, epsl, tau   # forza verticale, (K_bb)_22


# %% Arc-length
y = Y                                   # partenza: configurazione iniziale
lam = 0.0                               # fattore di carico nullo
dyp = 0.0;   dlp = 1.0                  # passo precedente fittizio
out = [(0.0, 0.0, 0.0, 0.0)]            # (Y - y)/L,  F/EA,  eps,  tau
print('passo    F/EA     |R_E|/s  |  |R_arco|/s^2')
for n in range(1, nmax + 1):
    yn, lamn = y, lam                               # centro della circonferenza
    _, Kn, _, _ = asta(yn)                          # rigidezza nel centro
    t = np.array([Fb, Kn])                          # direzione tangente
    t = s*t/np.hypot(c*t[0], Fb*t[1])               # lunghezza s
    if c**2*t[0]*dyp + Fb**2*t[1]*dlp < 0:
        t = -t                                      # stesso verso del passo prec.
    y, lam = yn + t[0], lamn + t[1]                 # punto predetto
    # %% Correttore di Newton-Raphson
    rE, rA = [], []                                 # storia dei residui
    for k in range(1, 31):
        Ty, K, epsl, tau = asta(y)
        R = np.array([Ty - lam*Fb,
                      (c*(y - yn))**2 + (Fb*(lam - lamn))**2 - s**2])   # residuo 2x1
        rE.append(abs(R[0])/s)
        rA.append(abs(R[1])/s**2)
        if rE[-1] < tol and rA[-1] < tol:           # convergenza
            break
        J = np.array([[K,                -Fb],
                      [2*c**2*(y - yn),  2*Fb**2*(lam - lamn)]])        # jacobiano
        dy = -np.linalg.solve(J, R)                 # passo di Newton
        y, lam = y + dy[0], lam + dy[1]
    if n <= 5 or n % 20 == 0:                       # stampa solo alcuni passi
        print(f'{n:4d}   {-lam*Fb/EA:+8.4f}   E:' + ''.join(f' {r:.0e}' for r in rE)
              + '   | arco:' + ''.join(f' {r:.0e}' for r in rA))
    if rE[-1] >= tol or rA[-1] >= tol:
        print(f'   -> nessuna convergenza al passo {n}')
        break
    dyp, dlp = y - yn, lam - lamn                   # memoria del passo
    out.append(((Y - y)/L, -lam*Fb/EA, epsl, tau))
    if (Y - y)/L > 2:                               # fine percorso
        break
out = np.array(out)

# %% Tabella dei punti notevoli e grafico
print(f'Passi arc-length: {n}')
print('%-24s %10s %10s %10s' % ('punto', '(Y-y)/L', 'F/EA', 'eps'))
Fprima = out[:, 1].copy()
Fprima[out[:, 0] >= Y/L] = -np.inf              # solo prima dell'orizzontale
imax = np.argmax(Fprima)
imin = np.argmin(out[:, 1])
nomi = ['massimo (punto limite)', 'minimo (punto limite)', 'fine percorso']
ii = [imax, imin, len(out) - 1]
for nome, i in zip(nomi, ii):
    print('%-24s %10.4f %+10.4f %+10.4f' % (nome, *out[i, :3]))
plt.plot(out[:, 0], out[:, 1], '-', lw=2)
plt.plot(out[ii, 0], out[ii, 1], 'o'); plt.grid(True)
plt.xlabel('$(Y-y)/L$'); plt.ylabel('$F/EA$')
plt.show()
