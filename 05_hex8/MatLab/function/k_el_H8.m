function[k_el, f_el] = k_el_H8(info_el, bx, by, bz, gp, gw, coord_el)

E = info_el(1);
nu = info_el(2);

lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));

C = lambda * [ones(3) zeros(3); zeros(3, 6)] + mu * diag([2 2 2 1 1 1]);   % 6 x 6

k_el = zeros(24);
f_el = zeros(24, 1);

ngauss = size(gw, 2);

for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            xi = gp(ig);
            eta = gp(jg);
            zeta = gp(kg);

            [N, dN_dxi] = forma_H8(xi, eta, zeta);

            J = dN_dxi * coord_el;             % (dX/dxi)^T, 3 x 3

            detJ = det(J);

            dN_dx = J\dN_dxi;                  % derivate rispetto a X, 3 x 8

            B = matrice_B_H8(dN_dx);           % 6 x 24

            A = zeros(3, 24);
            A(1, 1:3:22) = N;
            A(2, 2:3:23) = N;
            A(3, 3:3:24) = N;

            gwt = gw(ig) * gw(jg) * gw(kg) * detJ;          % dV

            k_el = k_el + B' * C * B * gwt;
            f_el = f_el + A' * [bx; by; bz] * gwt;
        end
    end
end
