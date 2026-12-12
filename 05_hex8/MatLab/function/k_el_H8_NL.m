function[k_el, t_el, f_el] = k_el_H8_NL(info_el, bx, by, bz, gp, gw, coord_el, coord_el_def)

E = info_el(1);
nu = info_el(2);
lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));

k_el = zeros(24);
t_el = zeros(24, 1);
f_el = zeros(24, 1);

ngauss = size(gw, 2);

for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            xi = gp(ig);
            eta = gp(jg);
            zeta = gp(kg);

            [N, dN_dxi] = forma_H8(xi, eta, zeta);

            J = dN_dxi * coord_el;                 % jacobiano iniziale (dX/dxi)^T

            detJ = det(J);

            dN_dX = J\dN_dxi;                      % derivate rispetto alle coordinate iniziali X

            F = coord_el_def' * dN_dX';            % gradiente di deformazione  F = sum x_a (x) grad0 N_a
            detF = det(F);                         % J = dv/dV
            dN_dx = F'\dN_dX;                      % derivate rispetto alle coordinate attuali x

            b = F * F';                            % Cauchy-Green sinistro (3 x 3)

            sigma = mu/detF * (b - eye(3)) + lambda/detF * log(detF) * eye(3);
            s_v = [sigma(1, 1); sigma(2, 2); sigma(3, 3); sigma(1, 2); sigma(1, 3); sigma(2, 3)];

            lambda_p = lambda/detF;                % costanti efficaci
            mu_p = (mu - lambda * log(detF))/detF;
            C = lambda_p * [ones(3) zeros(3); zeros(3, 6)] + mu_p * diag([2 2 2 1 1 1]);

            B = matrice_B_H8(dN_dx);               % 6 x 24 con le derivate spaziali

            G = dN_dx' * sigma * dN_dx;            % G(a,b) = grad N_a . sigma grad N_b  (8 x 8)

            A = zeros(3, 24);
            A(1, 1:3:22) = N;
            A(2, 2:3:23) = N;
            A(3, 3:3:24) = N;

            gwt = gw(ig) * gw(jg) * gw(kg) * detJ; % dV (configurazione iniziale)
            dv = detF * gwt;                       % dv = J dV (configurazione attuale)

            k_el = k_el + B' * C * B * dv;                     % K_c
            k_el = k_el + kron(G, eye(3)) * dv;                % K_sigma
            t_el = t_el + B' * s_v * dv;                       % forze interne
            f_el = f_el + A' * [bx; by; bz] * gwt;             % forze di volume (morte)
        end
    end
end
