function[k_el, t_el, f_el] = k_el_Q4_NL(info_el, bx, by, gp, gw, coord_el, coord_el_def)

E = info_el(1);
nu = info_el(2);
lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));

k_el = zeros(8);
t_el = zeros(8, 1);
f_el = zeros(8, 1);

ngauss = size(gw, 2);

for ig = 1:ngauss
    for jg = 1:ngauss
        xi = gp(ig);
        eta = gp(jg);


        N = 0.25 * [(1 - xi)*(1 - eta)  (1 + xi)*(1 - eta)  (1 + xi)*(1 + eta)  (1 - xi)*(1 + eta)];

        dN_dxi = 0.25 * [-(1 - eta)  (1 - eta)  (1 + eta)  -(1 + eta)
                         -(1 - xi)  -(1 + xi)  (1 + xi)  (1 - xi)];

        J = dN_dxi * coord_el;                 % jacobiano iniziale

        detJ = det(J);

        dN_dX = J\dN_dxi;                      % derivate rispetto alle coordinate iniziali X

        F = coord_el_def' * dN_dX';            % gradiente di deformazione  F = sum x_a (x) grad0 N_a
        detF = det(F);                         % J = dv/dV
        dN_dx = F'\dN_dX;                      % derivate rispetto alle coordinate attuali x

        b = F * F';                            % Cauchy-Green sinistro

        sigma = mu/detF * (b - eye(2)) + lambda/detF * log(detF) * eye(2);   

        lambda_p = lambda/detF;                % costanti efficaci 
        mu_p = (mu - lambda * log(detF))/detF;

        C = [lambda_p + 2 * mu_p      lambda_p          0
                 lambda_p       lambda_p + 2 * mu_p     0
                    0                    0            mu_p];

        B = zeros(3, 8);                       
        B(1, 1:2:7) = dN_dx(1, :);
        B(2, 2:2:8) = dN_dx(2, :);
        B(3, 1:2:7) = dN_dx(2, :);
        B(3, 2:2:8) = dN_dx(1, :);

        G = dN_dx' * sigma * dN_dx;            % G(a,b) = grad N_a . sigma grad N_b

        A = zeros(2, 8);
        A(1, 1:2:7) = N;
        A(2, 2:2:8) = N;

        gwt = gw(ig) * gw(jg) * detJ;          % dV (configurazione iniziale)
        dv = detF * gwt;                       % dv = J dV (configurazione attuale)

        k_el = k_el + B' * C * B * dv;                                 % K_c
        k_el = k_el + kron(G, eye(2)) * dv;                            % K_sigma
        t_el = t_el + B' * [sigma(1, 1); sigma(2, 2); sigma(1, 2)] * dv;
        f_el = f_el + A' * [bx; by] * gwt;
    end
end
