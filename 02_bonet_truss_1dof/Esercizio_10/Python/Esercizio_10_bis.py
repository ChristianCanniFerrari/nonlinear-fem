# Esercizio 10 bis - Arc-length: convergenza e diverse lunghezze d'arco
import numpy as np
import matplotlib.pyplot as plt

# %% 1. Modello (Box 1.2 di Bonet), uguale all'Esercizio 10
d = 2500.0; X = 2500.0; A0 = 100.0; E = 5e5
L0 = np.sqrt(X**2 + d**2); V = A0*L0; EA = E*A0
lfun = lambda x: np.sqrt(x**2 + d**2)           # l(x)
afun = lambda x: V/lfun(x)                      # a = V/l
sfun = lambda x: E*np.log(lfun(x)/L0)           # sigma = E ln(l/L0)
Tfun = lambda x: sfun(x)*afun(x)*x/lfun(x)      # T(x) = sigma a x/l
Kfun = lambda x: (afun(x)/lfun(x)*(E - 2*sfun(x))*(x/lfun(x))**2
                  + sfun(x)*afun(x)/lfun(x))

# %% 2. Arc-length per diverse lunghezze d'arco
Fb = -8e5; c = EA/L0; tol = 1e-10               # dati comuni
sv = np.array([0.02, 0.05, 0.1, 0.2, 0.4])*EA   # lunghezze d'arco
iref = 1                                        # stampo i residui per s = 0.05 EA
ris = []                                        # risultati di ogni s

for js, s in enumerate(sv):
    x = X; lam = 0.0                            # equilibrio scarico
    dxp = 0.0; dlp = 1.0                        # passo precedente fittizio
    xs = [x]; lams = [lam]; nit = []; storia = []
    if js == iref:
        print(f'Residui per s = {s/EA:.2f} EA')
        print('passo  F/EA     r = |R_E|/s + |R_arco|/s^2   | q   | p')
    for n in range(1, 2001):
        xn, lamn = x, lam                       # centro della circonferenza
        t = np.array([Fb, Kfun(xn)])            # predittore: tangente
        t = s*t/np.hypot(c*t[0], Fb*t[1])       # lunghezza s
        if c**2*t[0]*dxp + Fb**2*t[1]*dlp < 0:  # verso: avanti
            t = -t
        x, lam = xn + t[0], lamn + t[1]
        rE, rA, rT = [], [], []
        for k in range(1, 31):                  # correttore di Newton
            R = np.array([Tfun(x) - lam*Fb,
                          (c*(x - xn))**2 + (Fb*(lam - lamn))**2 - s**2])
            rE.append(abs(R[0])/s); rA.append(abs(R[1])/s**2)
            rT.append(rE[-1] + rA[-1])          # somma
            if rE[-1] < tol and rA[-1] < tol:
                break
            J = np.array([[Kfun(x),           -Fb],
                          [2*c**2*(x - xn),   2*Fb**2*(lam - lamn)]])
            dy = -np.linalg.solve(J, R)
            x, lam = x + dy[0], lam + dy[1]
        conv = rE[-1] < tol and rA[-1] < tol
        if js == iref and (n <= 3 or n % 10 == 0 or n in (8, 22, 74)):
            rT = np.array(rT)
            rv = rT[rT > 1e-13]                 # solo i residui significativi
            q = rv[1:]/rv[:-1]**2               # ~ costante
            p = np.log(rv[2:]/rv[1:-1])/np.log(rv[1:-1]/rv[:-2])   # ordine -> 2
            print(f'{n:4d}   {lam*Fb/EA:+8.4f}   r:'
                  + ''.join(f' {r:.1e}' for r in rT)
                  + '   | q:' + ''.join(f' {v:.2f}' for v in q)
                  + '   | p:' + ''.join(f' {v:.2f}' for v in p))
        storia.append(np.array(rT))
        if not conv:
            print(f'   -> s = {s/EA:.2f} EA: non converge al passo {n}')
            break
        nit.append(k - 1)                       # iterazioni di Newton del passo
        dxp, dlp = x - xn, lam - lamn
        xs.append(x); lams.append(lam)
        if abs(x) > 4*L0:
            break
    ris.append(dict(xs=np.array(xs), lams=np.array(lams), nit=np.array(nit),
                    storia=storia))

# %% 3. Tabella di confronto
print('\n  s/EA   passi   iter medie   iter max    F/EA max    F/EA min')
for js, s in enumerate(sv):
    Fs = ris[js]['lams']*Fb
    nit = ris[js]['nit']
    print(f'{s/EA:6.2f}  {len(nit):6d}  {nit.mean():10.2f}  {nit.max():9d}'
          f'   {Fs.max()/EA:+9.4f}   {Fs.min()/EA:+9.4f}')

# %% 4. Un grafico per ogni lunghezza d'arco
xc = np.linspace(-4.2*L0, 1.2*L0, 601)
col = plt.cm.tab10(np.arange(len(sv)))
simboli = ['o', 's', '^', 'D', 'v']
voci = [f's = {s/EA:.2f} EA ({len(r["nit"])} passi)' for s, r in zip(sv, ris)]
plt.figure(figsize=(10, 5.6))
for js, s in enumerate(sv):
    plt.subplot(2, 3, js + 1)
    plt.plot(xc/L0, Tfun(xc)/EA, 'k-', lw=1.3)
    plt.plot(ris[js]['xs']/L0, ris[js]['lams']*Fb/EA, '-' + simboli[js],
             color=col[js], ms=3, lw=0.9)
    plt.xlim(-4.5, 1.2); plt.ylim(-0.4, 0.2); plt.grid(True)
    plt.xlabel('$x/L_0$'); plt.ylabel('$F/EA$')
    plt.title(f's = {s/EA:.2f} EA:  {len(ris[js]["nit"])} passi')
plt.tight_layout()
plt.show()

# %% 5. Tutte le s in un unico grafico (completo + zoom sui punti limite)
plt.figure(figsize=(10, 4.2))
finestre = [((-4.5, 1.2), (-0.4, 0.2)), ((-1.0, 0.9), (-0.16, 0.16))]
titoli = ["Confronto tra le lunghezze d'arco", 'Zoom sui punti limite']
for ip in range(2):
    plt.subplot(1, 2, ip + 1)
    plt.plot(xc/L0, Tfun(xc)/EA, '-', color='0.6', lw=4, label='curva esatta')
    for js, s in enumerate(sv):
        ogni = max(1, round(0.1*EA/s))          # un simbolo ogni ~0.1
        plt.plot(ris[js]['xs']/L0, ris[js]['lams']*Fb/EA, '-' + simboli[js],
                 color=col[js], ms=4, lw=1.1, markevery=ogni, label=voci[js])
    plt.xlim(*finestre[ip][0]); plt.ylim(*finestre[ip][1]); plt.grid(True)
    plt.xlabel('$x/L_0$'); plt.ylabel('$F/EA$'); plt.title(titoli[ip])
plt.legend(loc='upper right', fontsize=7.5)
plt.tight_layout()
plt.show()

# %% 6. Iterazioni di Newton per passo e convergenza al primo passo
plt.figure(figsize=(10, 3.8))
plt.subplot(1, 2, 1)
for js in range(len(sv)):
    arco = np.arange(1, len(ris[js]['nit']) + 1)*sv[js]/EA   # arco percorso
    plt.plot(arco, ris[js]['nit'], '-' + simboli[js], color=col[js], ms=3, lw=1)
plt.grid(True); plt.xlabel('arco percorso  n s/EA')
plt.ylabel('iterazioni di Newton')
plt.title('Iterazioni del correttore per passo')
plt.subplot(1, 2, 2)
for js in range(len(sv)):
    r = ris[js]['storia'][0]
    plt.semilogy(np.arange(len(r)), r, '-' + simboli[js], color=col[js],
                 lw=1.3, label=voci[js])
plt.grid(True); plt.xlabel('iterazione k')
plt.ylabel(r'$|R^E|/s+|R^\Delta|/s^2$')
plt.title('Convergenza di Newton al primo passo'); plt.legend(fontsize=7.5)
plt.tight_layout()
plt.show()
