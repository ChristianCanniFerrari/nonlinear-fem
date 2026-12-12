function[k_el, f_el] = k_el_Q_4(info_el, bx, by, gp, gw, coord_el)

E = info_el(1);
nu = info_el(2);

lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));

C = [lambda + 2 *mu       lambda       0
        lambda      lambda + 2 * mu    0
          0                  0       mu];

k_el = zeros(8);
f_el = zeros(8, 1);

ngauss = size(gw, 2);

for ig = 1:ngauss
    for jg = 1:ngauss
        xi = gp(ig);
        eta = gp(jg);


        N = 0.25 * [(1 - xi)*(1 - eta)  (1 + xi)*(1 - eta)  (1 + xi)*(1 + eta)  (1 - xi)*(1 + eta)];

        dN_dxi = 0.25 * [-(1 - eta)  (1 - eta)  (1 + eta)  -(1 + eta)
                         -(1 - xi)  -(1 + xi)  (1 + xi)  (1 - xi)];

        J = dN_dxi * coord_el;

        detJ = det(J);

        dN_dx = J\dN_dxi;

        B = zeros(3, 8);
        B(1, 1:2:7) = dN_dx(1, :);
        B(2, 2:2:8) = dN_dx(2, :);
        B(3, 1:2:7) = dN_dx(2, :);
        B(3, 2:2:8) = dN_dx(1, :);

        A = zeros(2, 8);
        A(1, 1:2:7) = N;
        A(2, 2:2:8) = N;

        gwt = gw(ig) * gw(jg) * detJ;

        k_el = k_el + B' * C * B * gwt;
        f_el = f_el + A' * [bx;by] * gwt;
    end
end
