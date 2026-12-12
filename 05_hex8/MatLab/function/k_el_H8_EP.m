function[k_el, t_el, f_el, invCp_el_n, ep_el_n] = k_el_H8_EP(info_el, bx, by, bz, gp, gw, coord_el, coord_el_def, ...
                                                              invCp_el, ep_el)
% Hex8 mean dilatation elastoplastico (Bonet cap. 7, materiale 17 di FLagSHyP)
%   info_el = [E, nu, ty0, H]
%   invCp_el (3 x 3 x 8), ep_el (8 x 1): stato del passo convergente n nei punti di Gauss
%   invCp_el_n, ep_el_n: stato aggiornato (si salva nel main solo a convergenza)

E = info_el(1);                                % modulo di Young
nu = info_el(2);                               % coefficiente di Poisson
ty0 = info_el(3);                              % tensione di snervamento iniziale
H = info_el(4);                                % modulo di incrudimento
mu = E/(2 * (1 + nu));                         % modulo di taglio
kappa = E/(3 * (1 - 2 * nu));                  % modulo di compressibilita'

dv6 = [1; 1; 1; 0; 0; 0];                      % componenti di I in Voigt
Iv = diag([1 1 1 0.5 0.5 0.5]);                % identita' del quarto ordine in Voigt

k_el = zeros(24);                              % matrice tangente dell'elemento
t_el = zeros(24, 1);                           % forze interne
f_el = zeros(24, 1);                           % forze di volume
invCp_el_n = zeros(3, 3, 8);                   % stato aggiornato: C_p^-1
ep_el_n = zeros(8, 1);                         % stato aggiornato: deformazione plastica equivalente

ngauss = size(gw, 2);                          % punti di Gauss per direzione

%% 1. Primo ciclo: volumi e g = int B' dv6 dv (come nel k_el_H8_MD)
V_el = 0;                                      % volume iniziale
v_el = 0;                                      % volume attuale
g = zeros(24, 1);                              % g = int grad N dv
for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            [~, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));   % derivate nel riferimento
            J = dN_dxi * coord_el;                            % jacobiano dX/dxi
            dN_dX = J\dN_dxi;                                 % derivate rispetto a X
            F = coord_el_def' * dN_dX';                       % gradiente di deformazione
            dN_dx = F'\dN_dX;                                 % derivate rispetto a x
            gwt = gw(ig) * gw(jg) * gw(kg) * det(J);          % dV
            dv = det(F) * gwt;                                % dv = J dV
            V_el = V_el + gwt;                                % somma il volume iniziale
            v_el = v_el + dv;                                 % somma il volume attuale
            g = g + matrice_B_H8(dN_dx)' * dv6 * dv;          % somma B' dv6 dv
        end
    end
end

%% 2. Pressione dell'elemento con il potenziale di Hencky U = kappa/2 (ln J)^2 (6.103 con J bar)
Jb = v_el/V_el;                                % J bar = v/V
p = kappa * log(Jb)/Jb;                        % p = kappa ln(J bar)/J bar
kb = kappa/Jb - p;                             % kappa bar = J bar dp/dJ bar (per K_kappa)

%% 3. Secondo ciclo: punto di Gauss elastoplastico, forze interne, K_c e K_sigma
gpt = 0;                                       % contatore del punto di Gauss (1 ... 8)
for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            gpt = gpt + 1;                                       % punto di Gauss successivo
            [N, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));      % funzioni di forma e derivate nel riferimento
            J = dN_dxi * coord_el;                               % jacobiano dX/dxi
            dN_dX = J\dN_dxi;                                    % derivate rispetto a X
            F = coord_el_def' * dN_dX';                          % gradiente di deformazione
            detF = det(F);                                       % J = det F
            dN_dx = F'\dN_dX;                                    % derivate rispetto a x

            % parte deviatorica dal materiale elastoplastico, con lo stato del passo n
            [sigma_d, D_d, invCp_el_n(:, :, gpt), ep_el_n(gpt)] = ...
                punto_gauss_EP(F, invCp_el(:, :, gpt), ep_el(gpt), mu, H, ty0);

            sigma = sigma_d + p * eye(3);                        % sigma = sigma' + p I
            s_v = [sigma(1, 1); sigma(2, 2); sigma(3, 3); sigma(1, 2); sigma(1, 3); sigma(2, 3)];   % sigma in Voigt
            C = D_d + p * (dv6 * dv6' - 2 * Iv);                 % c^ + c_p (c_kappa e' in K_kappa)

            B = matrice_B_H8(dN_dx);                             % matrice B
            G = dN_dx' * sigma * dN_dx;                          % per K_sigma
            A = zeros(3, 24);                                    % funzioni di forma per le forze di volume
            A(1, 1:3:22) = N;                                    % componente x
            A(2, 2:3:23) = N;                                    % componente y
            A(3, 3:3:24) = N;                                    % componente z

            gwt = gw(ig) * gw(jg) * gw(kg) * det(J);             % dV
            dv = detF * gwt;                                     % dv

            k_el = k_el + B' * C * B * dv;                       % K_c
            k_el = k_el + kron(G, eye(3)) * dv;                  % K_sigma
            t_el = t_el + B' * s_v * dv;                         % forze interne
            f_el = f_el + A' * [bx; by; bz] * gwt;               % forze di volume
        end
    end
end

%% 4. K_kappa del mean dilatation: kappa bar v grad_m N grad_m N = kappa bar/v g g'
k_el = k_el + kb/v_el * (g * g');
