function[sig_g] = tensioni_H8(info_el, gp, coord_el, u_el)
% tensioni lineari nei punti di Gauss: una riga per punto, [s11 s22 s33 s12 s13 s23]

E = info_el(1);
nu = info_el(2);
lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));
C = lambda * [ones(3) zeros(3); zeros(3, 6)] + mu * diag([2 2 2 1 1 1]);

ngauss = numel(gp);
sig_g = zeros(ngauss^3, 6);
g = 0;

for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            [~, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));
            J = dN_dxi * coord_el;
            dN_dx = J\dN_dxi;
            g = g + 1;
            sig_g(g, :) = (C * matrice_B_H8(dN_dx) * u_el)';
        end
    end
end
