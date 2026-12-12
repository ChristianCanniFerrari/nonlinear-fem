# Hex8 mean dilatation elastoplastico (versione Python di punto_gauss_EP.m, k_el_H8_EP.m, forze_tangente_H8_EP.m)
import numpy as np
import scipy.sparse as sp
from funzioni_H8 import forma_H8, matrice_B_H8, matrice_A_H8, gdl_nodo

dv6 = np.array([1, 1, 1, 0, 0, 0.])                 # componenti di I in Voigt
Iv = np.diag([1, 1, 1, 0.5, 0.5, 0.5])              # identita' del quarto ordine in Voigt
VO = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]   # coppie di indici di Voigt: 11 22 33 12 13 23


def punto_gauss_EP(F, invCp, ep, mu, H, ty0):
    """Punto di Gauss elastoplastico: Hencky + Von Mises con incrudimento isotropo lineare (Bonet Box 7.1)
       F: gradiente di deformazione attuale; invCp, ep: stato del passo convergente n
       restituisce sigma' (3 x 3), c^ deviatorico in Voigt (6 x 6), stato aggiornato invCp_n, ep_n"""
    detF = np.linalg.det(F)                         # J = det F
    lnJ = np.log(detF)                              # ln J

    # 1. stato di prova (7.41): b_e^trial = F C_p^-1 F^T e direzioni principali
    be_tr = F @ invCp @ F.T                         # b_e di prova
    be_tr = (be_tr + be_tr.T)/2                     # simmetrizza (toglie gli errori di arrotondamento)
    lam2, n = np.linalg.eigh(be_tr)                 # autovalori (lambda_e^trial)^2 e direzioni n_alpha (colonne)
    le = 0.5*np.log(lam2)                           # ln lambda_e^trial

    # 2. tensione deviatorica di prova (7.43)
    tau = 2*mu*le - 2*mu/3*lnJ                      # tau'_aa = 2 mu ln lambda_e - 2/3 mu ln J
    N = np.linalg.norm(tau)                         # ||tau'^trial||

    # 3. controllo di snervamento (7.20)
    f = np.sqrt(3/2)*N - (ty0 + H*ep)               # f = sqrt(3/2) ||tau'|| - (ty0 + H ep)
    cab = 2*mu*np.eye(3) - 2*mu/3*np.ones((3, 3))   # c_ab elastico (7.64)

    # 4. return mapping radiale (7.54)-(7.61) e c_ab algoritmico (7.67)
    if f > 0:                                       # passo plastico
        dg = f/(3*mu + H)                           # moltiplicatore plastico incrementale (7.59)
        nu = tau/(np.sqrt(2/3)*N)                   # direzione del flusso (7.54)
        a = 2*mu*dg/(np.sqrt(2/3)*N)                # riduzione radiale della tensione
        tau = (1 - a)*tau                           # tau' aggiornata (7.60)
        le = le - dg*nu                             # ln lambda_e aggiornati (7.45)
        b = 2*mu/(3*mu + H) - 2*mu*np.sqrt(2/3)*dg/N        # coefficiente del termine in nu nu (7.67)
        cab = (1 - a)*cab - 2*mu*b*np.outer(nu, nu)         # c_ab algoritmico (7.67)
    else:                                           # passo elastico
        dg = 0.0                                    # nessuna nuova deformazione plastica

    # 5. tensione di Cauchy deviatorica (6.81)
    s = tau/detF                                    # sigma'_aa = tau'_aa / J
    sigma_d = n @ np.diag(s) @ n.T                  # sum_a s_a n_a n_a^T

    # 6. coefficienti del termine fuori diagonale della (7.62), con de l'Hopital se gli stretch sono uguali
    coef = np.zeros((3, 3))                         # coef[a, b] per a != b
    for a in range(3):
        for b in range(3):
            if a != b:
                if abs(lam2[a] - lam2[b]) > 1e-8*max(lam2[a], lam2[b]):     # stretch diversi
                    coef[a, b] = (s[a]*lam2[b] - s[b]*lam2[a])/(lam2[a] - lam2[b])
                else:                                                     # stretch uguali: limite (6.91)
                    coef[a, b] = (cab[b, b] - cab[a, b])/(2*detF) - s[a]

    # 7. modulo tangente deviatorico (7.62) in Voigt: D_IJ = c_ijkl con I = (ij), J = (kl)
    D_d = np.zeros((6, 6))
    for I, (i, j) in enumerate(VO):                 # indici della riga
        for Jv, (k, l) in enumerate(VO):            # indici della colonna
            c = 0.0
            for a in range(3):
                for b in range(3):
                    c += cab[a, b]/detF*n[i, a]*n[j, a]*n[k, b]*n[l, b]     # sum c_ab/J eta_aabb
                c -= 2*s[a]*n[i, a]*n[j, a]*n[k, a]*n[l, a]                # - sum 2 s_a eta_aaaa
                for b in range(3):
                    if b != a:
                        c += coef[a, b]*(n[i, a]*n[j, b]*n[k, a]*n[l, b]    # eta_abab
                                         + n[i, a]*n[j, b]*n[k, b]*n[l, a])  # eta_abba
            D_d[I, Jv] = c

    # 8. stato aggiornato (7.49)-(7.51)
    be = n @ np.diag(np.exp(2*le)) @ n.T            # b_e con i lambda_e aggiornati, stesse direzioni
    Fi = np.linalg.inv(F)                           # F^-1
    invCp_n = Fi @ be @ Fi.T                        # C_p^-1 = F^-1 b_e F^-T
    ep_n = ep + dg                                  # deformazione plastica equivalente (7.58)
    return sigma_d, D_d, invCp_n, ep_n


def k_el_H8_EP(info_el, bx, by, bz, gp, gw, coord_el, coord_el_def, invCp_el, ep_el):
    """Hex8 mean dilatation elastoplastico (k_el_H8_EP.m); info_el = [E, nu, ty0, H]
       invCp_el (8 x 3 x 3), ep_el (8): stato del passo n nei punti di Gauss; restituisce anche lo stato aggiornato"""
    E, nu, ty0, H = info_el                         # materiale
    mu = E/(2*(1 + nu))                             # modulo di taglio
    kappa = E/(3*(1 - 2*nu))                        # modulo di compressibilita'
    k_el = np.zeros((24, 24)); t_el = np.zeros(24); f_el = np.zeros(24)     # tangente, forze interne, forze di volume
    invCp_el_n = np.zeros((8, 3, 3)); ep_el_n = np.zeros(8)                 # stato aggiornato
    ng = len(gw)                                    # punti di Gauss per direzione

    # 1. primo ciclo: volumi e g = int B' dv6 dv (come nel k_el_H8_MD)
    V_el = 0.0; v_el = 0.0; g = np.zeros(24)        # volume iniziale, volume attuale, g
    for ig in range(ng):
        for jg in range(ng):
            for kg in range(ng):
                _, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])    # derivate nel riferimento
                J = dN_dxi @ coord_el                            # jacobiano dX/dxi
                dN_dX = np.linalg.solve(J, dN_dxi)               # derivate rispetto a X
                F = coord_el_def.T @ dN_dX.T                     # gradiente di deformazione
                dN_dx = np.linalg.solve(F.T, dN_dX)              # derivate rispetto a x
                gwt = gw[ig]*gw[jg]*gw[kg]*np.linalg.det(J)     # dV
                dv = np.linalg.det(F)*gwt                        # dv = J dV
                V_el += gwt                                      # somma il volume iniziale
                v_el += dv                                       # somma il volume attuale
                g += matrice_B_H8(dN_dx).T @ dv6*dv              # somma B' dv6 dv

    # 2. pressione dell'elemento con U = kappa/2 (ln J)^2 (6.103 con J bar)
    Jb = v_el/V_el                                  # J bar = v/V
    p = kappa*np.log(Jb)/Jb                         # p = kappa ln(J bar)/J bar
    kb = kappa/Jb - p                               # kappa bar = J bar dp/dJ bar

    # 3. secondo ciclo: punto di Gauss elastoplastico, forze interne, K_c e K_sigma
    gpt = 0                                         # contatore del punto di Gauss
    for ig in range(ng):
        for jg in range(ng):
            for kg in range(ng):
                N, dN_dxi = forma_H8(gp[ig], gp[jg], gp[kg])    # funzioni di forma e derivate
                J = dN_dxi @ coord_el                            # jacobiano dX/dxi
                dN_dX = np.linalg.solve(J, dN_dxi)               # derivate rispetto a X
                F = coord_el_def.T @ dN_dX.T                     # gradiente di deformazione
                detF = np.linalg.det(F)                          # J = det F
                dN_dx = np.linalg.solve(F.T, dN_dX)              # derivate rispetto a x

                # parte deviatorica dal materiale elastoplastico, con lo stato del passo n
                sigma_d, D_d, invCp_el_n[gpt], ep_el_n[gpt] = punto_gauss_EP(F, invCp_el[gpt], ep_el[gpt], mu, H, ty0)

                sigma = sigma_d + p*np.eye(3)                    # sigma = sigma' + p I
                s_v = np.array([sigma[0, 0], sigma[1, 1], sigma[2, 2], sigma[0, 1], sigma[0, 2], sigma[1, 2]])   # Voigt
                C = D_d + p*(np.outer(dv6, dv6) - 2*Iv)          # c^ + c_p (c_kappa e' in K_kappa)

                B = matrice_B_H8(dN_dx)                          # matrice B
                G = dN_dx.T @ sigma @ dN_dx                      # per K_sigma
                A = matrice_A_H8(N)                              # funzioni di forma per le forze di volume
                gwt = gw[ig]*gw[jg]*gw[kg]*np.linalg.det(J)     # dV
                dv = detF*gwt                                    # dv

                k_el += B.T @ C @ B*dv                           # K_c
                k_el += np.kron(G, np.eye(3))*dv                 # K_sigma
                t_el += B.T @ s_v*dv                             # forze interne
                f_el += A.T @ np.array([bx, by, bz])*gwt         # forze di volume
                gpt += 1                                         # punto di Gauss successivo

    # 4. K_kappa del mean dilatation
    k_el += kb/v_el*np.outer(g, g)                  # kappa bar/v g g'
    return k_el, t_el, f_el, invCp_el_n, ep_el_n


def forze_tangente_H8_EP(x_gl, nodes, elements, materials, kc, bvol, gp, gw, invCp_gl, ep_gl):
    """come forze_tangente_H8_MD con k_el_H8_EP (forze_tangente_H8_EP.m)
       invCp_gl (nel x 8 x 3 x 3), ep_gl (nel x 8): stato del passo n; restituisce anche lo stato aggiornato"""
    nnod = nodes.shape[0]; nel = elements.shape[0]                       # numero di nodi e di elementi
    I = np.zeros((576, nel), dtype=int); Jc = np.zeros((576, nel), dtype=int); V = np.zeros((576, nel))   # matrice sparsa
    t_gl = np.zeros(3*nnod); fv_gl = np.zeros(3*nnod)                    # forze interne e di volume
    invCp_gl_n = np.zeros_like(invCp_gl); ep_gl_n = np.zeros_like(ep_gl) # stato aggiornato
    X_gl = nodes[:, 1:4].ravel(); x = x_gl.reshape(-1, 3)                # posizioni iniziali e attuali
    for i in range(nel):
        node_el = elements[i, 2:10].astype(int)                          # nodi dell'elemento
        gdl_el = np.array([gdl_nodo(n) for n in node_el]).ravel()        # gradi di liberta' dell'elemento
        info_el = materials[int(elements[i, 1]) - 1, 1:5]                # [E, nu, ty0, H]
        k_el, t_el, f_el, invCp_gl_n[i], ep_gl_n[i] = k_el_H8_EP(info_el, bvol[i, 0], bvol[i, 1], bvol[i, 2], gp, gw,
                                                                 nodes[node_el - 1, 1:4], x[node_el - 1],
                                                                 invCp_gl[i], ep_gl[i])      # elemento con il suo stato
        I[:, i] = np.tile(gdl_el, 24); Jc[:, i] = np.repeat(gdl_el, 24); V[:, i] = k_el.ravel(order='F')  # come in MATLAB
        t_gl[gdl_el] += t_el; fv_gl[gdl_el] += f_el                      # assembla le forze
    k_gl = sp.csc_matrix((V.ravel(order='F'), (I.ravel(order='F'), Jc.ravel(order='F'))), shape=(3*nnod, 3*nnod))
    if np.any(kc[:, 1:4]):                                               # molle concentrate
        d = np.zeros(3*nnod)
        for r in kc:
            gg = gdl_nodo(int(r[0])); d[gg] += r[1:4]                    # rigidezza della molla
            t_gl[gg] += r[1:4]*(x_gl[gg] - X_gl[gg])                     # forza della molla
        k_gl = k_gl + sp.diags(d)
    return t_gl, k_gl.tocsc(), fv_gl, invCp_gl_n, ep_gl_n
