# Generazione dei file di input dei tralicci (Lezione 6)
import numpy as np, os
QUI = os.path.dirname(os.path.abspath(__file__))
E, A, t = 210000.0, 1.0, 2.0

def scrivi(nome, nodes, elements, bc, loads):
    c = os.path.join(QUI, 'dati', nome); os.makedirs(c, exist_ok=True)
    for f, M in (('nodes', nodes), ('elements', elements), ('bc', bc), ('loads', loads)):
        np.savetxt(os.path.join(c, f + '_' + nome + '.txt'), np.atleast_2d(M), fmt='%.10g')

# Treppiede 3D
r, h = 100.0, 20.0
nodes = np.array([[1, r, 0, 0], [2, r*np.cos(2*np.pi/3), r*np.sin(2*np.pi/3), 0],
                  [3, r*np.cos(4*np.pi/3), r*np.sin(4*np.pi/3), 0], [4, 0, 0, h]])
elements = np.array([[1, 1, 4, E, A], [2, 2, 4, E, A], [3, 3, 4, E, A]])
bc = np.c_[np.arange(1, 4), np.ones((3, 3)), np.zeros((3, 3))]
scrivi('Treppiede', nodes, elements, bc, [[4, 2, 1, -100]])

# Mensola (esercizi 2 e 3)
Lt = 100.0; m = int(round(Lt/t))
nodes = []
for i in range(1, m + 2):
    nodes += [[2*i - 1, (i - 1)*t, -t/2], [2*i, (i - 1)*t, t/2]]
conn = [[2*i - 1, 2*i] for i in range(1, m + 2)]
for i in range(1, m + 1):
    conn += [[2*i - 1, 2*i + 1], [2*i, 2*i + 2], [2*i - 1, 2*i + 2]]
elements = [[k + 1, a, b, E, A] for k, (a, b) in enumerate(conn)]
bc = [[1, 1, 1, 0, 0], [2, 1, 1, 0, 0]]
EI = E*2*A*(t/2)**2; nn = 2*(m + 1)
Pref = EI/Lt**2
scrivi('Mensola', nodes, elements, bc, [[nn - 1, 0, -Pref/2], [nn, 0, -Pref/2]])
Pcr = np.pi**2*EI/(4*Lt**2)
scrivi('Mensola_assiale', nodes, elements, bc, [[nn - 1, -Pcr/2, 0], [nn, -Pcr/2, 0]])

# Telaio a L (esercizio 4)
Lt = 120.0; a = 24.0; m = int(round(Lt/t))
Xo = [[0.0, i*t] for i in range(m + 1)] + [[j*t, Lt] for j in range(1, m + 1)]
Xi = [[t, i*t] for i in range(m)] + [[j*t, Lt - t] for j in range(2, m + 1)]
no = len(Xo); X = Xo + Xi
inn = [no + k for k in list(range(1, m + 1)) + [m, m] + list(range(m + 1, 2*m))]   # numerazione da 1
conn = [[k, k + 1] for k in range(1, no)] + [[no + k, no + k + 1] for k in range(1, 2*m - 1)] \
       + [[k, inn[k - 1]] for k in range(1, no + 1)]
for k in range(1, no):
    if inn[k] != inn[k - 1]:
        conn.append([k, inn[k]])
nodes = [[i + 1] + p for i, p in enumerate(X)]
elements = [[k + 1, a_, b, E, A] for k, (a_, b) in enumerate(conn)]
bc = [[1, 1, 1, 0, 0], [no, 1, 1, 0, 0]]
kF = m + 1 + int(round(a/t))
scrivi('Telaio', nodes, elements, bc, [[kF, 0, -100]])
print('dati scritti: Treppiede, Mensola, Mensola_assiale, Telaio (%d nodi, %d aste)' % (len(X), len(conn)))
