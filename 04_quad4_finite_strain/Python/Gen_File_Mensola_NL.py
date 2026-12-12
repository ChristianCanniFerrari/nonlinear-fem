# Mensola L = 10, h = 1, mesh 80 x 4, incastro in x = 0, carico in punta P = lam*EI/L^2
import numpy as np
from funzioni_Q4_NL import scrivi

L = 10; h = 1; nx = 80; ny = 4
E = 1e4
nu = 0

xs = np.linspace(0, L, nx + 1); ys = np.linspace(-h/2, h/2, ny + 1)
idn = lambda i, j: j*(nx + 1) + i + 1

nodes = np.array([[idn(i, j), xs[i], ys[j]] for j in range(ny + 1) for i in range(nx + 1)])
elements = np.array([[j*nx + i + 1, 1, idn(i, j), idn(i + 1, j), idn(i + 1, j + 1), idn(i, j + 1)]
                     for j in range(ny) for i in range(nx)])
incastro = np.array([idn(0, j) for j in range(ny + 1)])
bc = np.c_[incastro, np.ones(ny + 1), np.ones(ny + 1), np.zeros(ny + 1), np.zeros(ny + 1)]
EI = E*h**3/12; Pref = EI/L**2                      # lam = P*L^2/EI
w = np.ones(ny + 1); w[[0, -1]] = 0.5; w = w/w.sum()
punta = np.array([idn(nx, j) for j in range(ny + 1)])
loads = np.c_[punta, np.zeros(ny + 1), -Pref*w]
kc = np.array([[1, 0, 0]])                          # nessuna molla
materials = np.array([[1, E, nu]])

scrivi('Mensola_NL', nodes=nodes, elements=elements, bc=bc, loads=loads, kc=kc, materials=materials)
