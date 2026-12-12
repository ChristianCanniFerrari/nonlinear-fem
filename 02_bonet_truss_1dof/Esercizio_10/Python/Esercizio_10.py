# Esercizio 10 - Traliccio di Bonet: controllo di forza e arc-length
import numpy as np
import matplotlib.pyplot as plt
np.seterr(all='ignore')                         # oltre q il Newton di forza da' NaN

# %% 1. Modello (Box 1.2 di Bonet)
d = 2500.0; X = 2500.0; A0 = 100.0; E = 5e5     # [mm], [mm^2], [MPa]
L0 = np.sqrt(X**2 + d**2); V = A0*L0; EA = E*A0
lfun = lambda x: np.sqrt(x**2 + d**2)           # lunghezza attuale
afun = lambda x: V/lfun(x)                      # area attuale
sfun = lambda x: E*np.log(lfun(x)/L0)           # tensione (legge log)
Tfun = lambda x: sfun(x)*afun(x)*x/lfun(x)      # forza interna
Kfun = lambda x: (afun(x)/lfun(x)*(E - 2*sfun(x))*(x/lfun(x))**2
                  + sfun(x)*afun(x)/lfun(x))    # rigidezza tangente

# %% 2. Controllo di forza: Newton a incrementi di carico
nincr = 30; dF = -8e5; tol = 1e-10
x = X; F = 0.0                                  # equilibrio scarico
xs = [X]; Fs = [0.0]                            # punti convergenti
for i in range(1, nincr + 1):
    F = F + dF                                  # nuovo carico
    print(f'inc {i:2d}  F/EA = {F/EA:+.3f}   |R/F| =', end='')
    for k in range(1, 31):
        R = Tfun(x) - F                         # residuo
        print(f' {abs(R/F):.0e}', end='')
        if abs(R/F) < tol:                      # convergenza
            break
        x = x - R/Kfun(x)                       # passo di Newton
    print()
    if not abs(R/F) < tol:                      # vero anche se R e' NaN
        print('   -> nessuna convergenza: oltre un punto limite')
        break
    xs.append(x); Fs.append(F)

# %% 3. Arc-length
Fb = -8e5; c = EA/L0; s = 0.05*EA
x = X; lam = 0.0                                # equilibrio scarico
dxp = 0.0; dlp = 1.0                            # passo precedente fittizio
xa = [x]; lama = [lam]                          # punti convergenti
for n in range(1, 201):
    xn, lamn = x, lam                           # centro della circonferenza
    t = np.array([Fb, Kfun(xn)])                # predittore: tangente
    t = s*t/np.hypot(c*t[0], Fb*t[1])           # lunghezza s
    if c**2*t[0]*dxp + Fb**2*t[1]*dlp < 0:      # verso: avanti
        t = -t
    x, lam = xn + t[0], lamn + t[1]             # punto predetto
    rE, rA = [], []                             # storia dei residui
    for k in range(1, 31):                      # correttore: Newton 2x2
        R = np.array([Tfun(x) - lam*Fb,
                      (c*(x - xn))**2 + (Fb*(lam - lamn))**2 - s**2])
        rE.append(abs(R[0])/s); rA.append(abs(R[1])/s**2)
        if rE[-1] < tol and rA[-1] < tol:
            break
        J = np.array([[Kfun(x),           -Fb],
                      [2*c**2*(x - xn),   2*Fb**2*(lam - lamn)]])
        dy = -np.linalg.solve(J, R)
        x, lam = x + dy[0], lam + dy[1]         # passo di Newton
    if n <= 3 or n % 10 == 0 or k > 4:          # stampa alcuni passi
        print(f'passo {n:2d}  F/EA = {lam*Fb/EA:+.4f}   E:' + ''.join(f' {r:.0e}' for r in rE)
              + '   | arco:' + ''.join(f' {r:.0e}' for r in rA))
    dxp, dlp = x - xn, lam - lamn               # memoria del passo
    xa.append(x); lama.append(lam)
    if abs(x) > 4*L0:                           # fine percorso
        break
xa = np.array(xa); lama = np.array(lama)
Fa = lama*Fb                                    # carico vero
print(f'{n} passi;  F/EA da {Fa.min()/EA:+.4f} a {Fa.max()/EA:+.4f}')

# %% 4. Confronto
xs = np.array(xs); Fs = np.array(Fs)
xc = np.linspace(-4.2*L0, 1.2*L0, 601)
plt.subplot(1, 2, 1)
plt.plot(xc/L0, Tfun(xc)/EA, 'k-', label='curva $F=T(x)$')
plt.plot(xa/L0, Fa/EA, 'b.', label='arc-length')
plt.plot(xs/L0, Fs/EA, 'ro', mfc='none', label='controllo di forza')
plt.grid(True); plt.xlabel('$x/L_0$'); plt.ylabel('$F/EA$'); plt.legend()
plt.subplot(1, 2, 2)
plt.plot(range(n + 1), lama, 'b.-'); plt.grid(True); plt.xlabel('passo'); plt.ylabel(r'$\lambda$')
plt.show()
