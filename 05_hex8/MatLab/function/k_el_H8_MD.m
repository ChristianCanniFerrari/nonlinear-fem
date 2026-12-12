function[k_el, t_el, f_el, p_el] = k_el_H8_MD(info_el, bx, by, bz, gp, gw, coord_el, coord_el_def, md)
% Hex8 a deformazioni finite, neo-Hookeano quasi incomprimibile
%   md = 1: mean dilatation (pressione costante nell'elemento, Bonet 9.5)
%   md = 0: standard (p = kappa (J - 1) in ogni punto di Gauss)
% p_el = pressione media dell'elemento kappa (v - V)/V

E = info_el(1);
nu = info_el(2);
mu = E/(2 * (1 + nu));
kappa = E/(3 * (1 - 2 * nu));

dv6 = [1; 1; 1; 0; 0; 0];                  % componenti di I in Voigt
Iv = diag([1 1 1 0.5 0.5 0.5]);            % identita' del quarto ordine in Voigt

k_el = zeros(24);
t_el = zeros(24, 1);
f_el = zeros(24, 1);

ngauss = size(gw, 2);

%% 1. Primo ciclo: volume iniziale, volume attuale, g = int B' dv6 dv
V_el = 0;
v_el = 0;
g = zeros(24, 1);

for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            [~, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));
            J = dN_dxi * coord_el;
            dN_dX = J\dN_dxi;
            F = coord_el_def' * dN_dX';
            dN_dx = F'\dN_dX;

            gwt = gw(ig) * gw(jg) * gw(kg) * det(J);   % dV
            dv = det(F) * gwt;                         % dv = J dV

            V_el = V_el + gwt;
            v_el = v_el + dv;
            g = g + matrice_B_H8(dN_dx)' * dv6 * dv;
        end
    end
end

p_el = kappa * (v_el - V_el)/V_el;         % pressione dell'elemento (9.53)

%% 2. Secondo ciclo: tensioni, forze interne, K_c e K_sigma
for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            [N, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));
            J = dN_dxi * coord_el;
            dN_dX = J\dN_dxi;
            F = coord_el_def' * dN_dX';
            detF = det(F);
            dN_dx = F'\dN_dX;
            b = F * F';
            Ib = trace(b);

            if md == 1
                p = p_el;                          % la stessa in tutti i punti
            else
                p = kappa * (detF - 1);            % punto per punto
            end

            sigma = mu * detF^(-5/3) * (b - Ib/3 * eye(3)) + p * eye(3);
            s_v = [sigma(1, 1); sigma(2, 2); sigma(3, 3); sigma(1, 2); sigma(1, 3); sigma(2, 3)];

            bv = [b(1, 1); b(2, 2); b(3, 3); b(1, 2); b(1, 3); b(2, 3)];
            C = 2 * mu * detF^(-5/3) * (Ib/3 * Iv - (bv * dv6' + dv6 * bv')/3 + Ib/9 * (dv6 * dv6')) ...  % c deviatorico
                + p * (dv6 * dv6' - 2 * Iv);                                                       % c di pressione
            if md == 0
                C = C + kappa * detF * (dv6 * dv6');   % c_kappa nel punto
            end

            B = matrice_B_H8(dN_dx);
            G = dN_dx' * sigma * dN_dx;

            A = zeros(3, 24);
            A(1, 1:3:22) = N;
            A(2, 2:3:23) = N;
            A(3, 3:3:24) = N;

            gwt = gw(ig) * gw(jg) * gw(kg) * det(J);
            dv = detF * gwt;

            k_el = k_el + B' * C * B * dv;                     % K_c
            k_el = k_el + kron(G, eye(3)) * dv;                % K_sigma
            t_el = t_el + B' * s_v * dv;                       % forze interne
            f_el = f_el + A' * [bx; by; bz] * gwt;             % forze di volume
        end
    end
end

%% 3. K_kappa (solo mean dilatation)
if md == 1
    k_el = k_el + kappa/V_el * (g * g');
end
