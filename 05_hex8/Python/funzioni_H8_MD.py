# Hex8 quasi incomprimibile: standard e mean dilatation (versione Python di k_el_H8_MD.m e forze_tangente_H8_MD.m)
import numpy as np
import scipy.sparse as sp
from funzioni_H8 import forma_H8, matrice_B_H8, matrice_A_H8, gdl_nodo

dv6 = np.array([1, 1, 1, 0, 0, 0.])           # componenti di I in Voigt
Iv = np.diag([1, 1, 1, 0.5, 0.5, 0.5])        # identita' del quarto ordine in Voigt


def k_el_H8_MD(info_el, bx, by, bz, gp, gw, coord_el, coord_el_def, md):
    """Hex8 a deformazioni finite, neo-Hookeano quasi incomprimibile (k_el_H8_MD.m)
       md = 1: mean dilatation (pressione costante nell'elemento, Bonet 9.5)
       md = 0: standard (p = kappa (J - 1) in ogni punto di Gauss)
       restituisce tangente, forze interne, forze di volume e pressione media dell'elemento"""
    E, nu = info_el[0], info_el[1]
    mu = E/(2*(1 + nu))
    kappa = E/(3*(1 - 2*nu))
    k_el = np.zeros((24, 24)); t_el = np.zeros(24); f_el = np.zeros(24)
    ng = len(gw)

    # 1. primo ciclo: volume iniziale, volume attuale, g = int B' dv6 dv
    V_el = 0.0; v_el = 0.0; g = np.zeros(24)
    for ig in range(ng):
        for jg in range(ng):
            for kg in range(ng):
                _, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])
                J = dN_dxi @ coord_el
                dN_dX = np.linalg.solve(J, dN_dxi)
                F = coord_el_def.T @ dN_dX.T
                dN_dx = np.linalg.solve(F.T, dN_dX)
                gwt = gw[ig]*gw[jg]*gw[kg]*np.linalg.det(J)     # dV
                dv = np.linalg.det(F)*gwt                        # dv = J dV
                V_el += gwt
                v_el += dv
                g += matrice_B_H8(dN_dx).T @ dv6*dv
    p_el = kappa*(v_el - V_el)/V_el                              # pressione dell'elemento (9.53)

    # 2. secondo ciclo: tensioni, forze interne, K_c e K_sigma
    for ig in range(ng):
        for jg in range(ng):
            for kg in range(ng):
                N, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])
                J = dN_dxi @ coord_el
                dN_dX = np.linalg.solve(J, dN_dxi)
                F = coord_el_def.T @ dN_dX.T
                detF = np.linalg.det(F)
                dN_dx = np.linalg.solve(F.T, dN_dX)
                b = F @ F.T
                Ib = np.trace(b)

                if md == 1:
                    p = p_el                                     # la stessa in tutti i punti
                else:
                    p = kappa*(detF - 1)                         # punto per punto

                sigma = mu*detF**(-5/3)*(b - Ib/3*np.eye(3)) + p*np.eye(3)
                s_v = np.array([sigma[0, 0], sigma[1, 1], sigma[2, 2], sigma[0, 1], sigma[0, 2], sigma[1, 2]])

                bv = np.array([b[0, 0], b[1, 1], b[2, 2], b[0, 1], b[0, 2], b[1, 2]])
                C = 2*mu*detF**(-5/3)*(Ib/3*Iv - (np.outer(bv, dv6) + np.outer(dv6, bv))/3 + Ib/9*np.outer(dv6, dv6)) \
                    + p*(np.outer(dv6, dv6) - 2*Iv)                      # c deviatorico + c di pressione
                if md == 0:
                    C = C + kappa*detF*np.outer(dv6, dv6)        # c_kappa nel punto

                B = matrice_B_H8(dN_dx)
                G = dN_dx.T @ sigma @ dN_dx
                A = matrice_A_H8(N)
                gwt = gw[ig]*gw[jg]*gw[kg]*np.linalg.det(J)
                dv = detF*gwt

                k_el += B.T @ C @ B*dv                           # K_c
                k_el += np.kron(G, np.eye(3))*dv                 # K_sigma
                t_el += B.T @ s_v*dv                             # forze interne
                f_el += A.T @ np.array([bx, by, bz])*gwt         # forze di volume

    # 3. K_kappa (solo mean dilatation)
    if md == 1:
        k_el += kappa/V_el*np.outer(g, g)
    return k_el, t_el, f_el, p_el


def forze_tangente_H8_MD(x_gl, nodes, elements, materials, kc, bvol, gp, gw, md):
    """come forze_tangente_H8, con k_el_H8_MD; restituisce anche la pressione media di ogni elemento"""
    nnod = nodes.shape[0]; nel = elements.shape[0]
    I = np.zeros((576, nel), dtype=int); Jc = np.zeros((576, nel), dtype=int); V = np.zeros((576, nel))
    t_gl = np.zeros(3*nnod); fv_gl = np.zeros(3*nnod); p_el = np.zeros(nel)
    X_gl = nodes[:, 1:4].ravel(); x = x_gl.reshape(-1, 3)
    for i in range(nel):
        node_el = elements[i, 2:10].astype(int)
        gdl_el = np.array([gdl_nodo(n) for n in node_el]).ravel()
        info_el = materials[int(elements[i, 1]) - 1, 1:3]
        k_el, t_el, f_el, p_el[i] = k_el_H8_MD(info_el, bvol[i, 0], bvol[i, 1], bvol[i, 2], gp, gw,
                                               nodes[node_el - 1, 1:4], x[node_el - 1], md)
        I[:, i] = np.tile(gdl_el, 24); Jc[:, i] = np.repeat(gdl_el, 24); V[:, i] = k_el.ravel(order='F')
        t_gl[gdl_el] += t_el; fv_gl[gdl_el] += f_el
    k_gl = sp.csc_matrix((V.ravel(order='F'), (I.ravel(order='F'), Jc.ravel(order='F'))), shape=(3*nnod, 3*nnod))
    if np.any(kc[:, 1:4]):                                       # molle concentrate
        d = np.zeros(3*nnod)
        for r in kc:
            gg = gdl_nodo(int(r[0])); d[gg] += r[1:4]
            t_gl[gg] += r[1:4]*(x_gl[gg] - X_gl[gg])
        k_gl = k_gl + sp.diags(d)
    return t_gl, k_gl.tocsc(), fv_gl, p_el


def dati_Flessione_H8(Lx, Ly, L_mesh, t, q_star, E, nu):
    """trave in flessione pura come strato di Hex8 (dati_Flessione_H8.m): nodes, elements, bc, loads, kc, materials"""
    from funzioni_H8 import estrudi_Q4
    # 1. numero di suddivisioni
    nx = round(Lx/L_mesh)                            # numero di elementi lungo X
    ny = round(Ly/L_mesh)                            # numero di elementi lungo Y
    # 2. nodi del Quad4 (griglia strutturata)
    x_vec = np.linspace(0, Lx, nx + 1)               # coordinate X delle colonne di nodi
    y_vec = np.linspace(0, Ly, ny + 1)               # coordinate Y delle righe di nodi
    X, Y = np.meshgrid(x_vec, y_vec)                 # griglia: righe = Y, colonne = X
    nodes_coords = np.c_[X.ravel(order='F'), Y.ravel(order='F')]   # letta per colonne, come X(:) in MATLAB
    nnod2 = nodes_coords.shape[0]                    # numero di nodi del Quad4
    nodes2 = np.c_[np.arange(1, nnod2 + 1), nodes_coords]          # matrice nodi 2D: [ID, X, Y]
    # 3. elementi del Quad4 (numerazione antioraria)
    connet = []
    for c in range(1, nx + 1):                       # ciclo sulle colonne di elementi
        for r in range(1, ny + 1):                   # ciclo sulle righe di elementi
            n1 = r + (c - 1)*(ny + 1)                # nodo in basso a sinistra
            n2 = r + c*(ny + 1)                      # nodo in basso a destra
            n3 = r + 1 + c*(ny + 1)                  # nodo in alto a destra
            n4 = r + 1 + (c - 1)*(ny + 1)            # nodo in alto a sinistra
            connet.append([n1, n2, n3, n4])
    nel = len(connet)
    elements2 = np.c_[np.arange(1, nel + 1), np.ones(nel), np.array(connet)]   # [ID, materiale, n1 ... n4]
    # 4. strato di Hex8
    nodes, elements = estrudi_Q4(nodes2, elements2, t)
    nnod = nodes.shape[0]
    # 5. carichi: q(y) lineare sul bordo destro
    tol = 1e-5
    nodi_dx = np.where(np.abs(nodes_coords[:, 0] - Lx) < tol)[0]
    nodi_dx = nodi_dx[np.argsort(nodes_coords[nodi_dx, 1])]        # ordinati dal basso verso l'alto
    y_dx = nodes_coords[nodi_dx, 1]
    Fx = np.zeros(len(nodi_dx))
    q_fun = lambda y: q_star*((y - Ly/2)/(Ly/2))
    for i in range(len(nodi_dx) - 1):                # ciclo sui lati del bordo destro
        Lel = y_dx[i + 1] - y_dx[i]
        q1, q2 = q_fun(y_dx[i]), q_fun(y_dx[i + 1])
        Fx[i] += Lel/6*(2*q1 + q2)                   # forze consistenti del carico lineare sul lato
        Fx[i + 1] += Lel/6*(q1 + 2*q2)
    z = np.zeros(len(nodi_dx))
    loads = np.r_[np.c_[nodi_dx + 1, t*Fx/2, z, z],                # meta' sulla faccia Z = 0
                  np.c_[nodi_dx + 1 + nnod2, t*Fx/2, z, z]]        # meta' sulla faccia Z = t
    # 6. vincoli: [n, fx, fy, fz, ux, uy, uz]
    bc = np.c_[np.arange(1, nnod + 1), np.zeros((nnod, 2)), np.ones(nnod), np.zeros((nnod, 3))]   # u_z = 0 ovunque
    bc[np.abs(nodes[:, 1]) < tol, 1] = 1                           # u_x = 0 su X = 0
    origine = (np.abs(nodes[:, 1]) < tol) & (np.abs(nodes[:, 2]) < tol)
    bc[origine, 2] = 1                                             # u_y = 0 nell'origine
    # 7. molle e materiale
    kc = np.array([[1, 0, 0, 0.]])
    materials = np.array([[1, E, nu]])
    return nodes, elements, bc, loads, kc, materials
