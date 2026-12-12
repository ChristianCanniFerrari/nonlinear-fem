function[s_gp] = tensioni_Quad4_NL(info_el, gp, coord_el, coord_el_def)

E = info_el(1);
nu = info_el(2);
lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));

ngauss = length(gp);
s_gp = zeros(ngauss^2, 3);
ip = 0;

for ig = 1:ngauss
    for jg = 1:ngauss
        xi = gp(ig);
        eta = gp(jg);
        dN_dxi = 0.25 * [-(1 - eta)  (1 - eta)  (1 + eta)  -(1 + eta)
                         -(1 - xi)  -(1 + xi)  (1 + xi)  (1 - xi)];
        dN_dX = (dN_dxi * coord_el)\dN_dxi;

        F = coord_el_def' * dN_dX';
        detF = det(F);
        sigma = mu/detF * (F * F' - eye(2)) + lambda/detF * log(detF) * eye(2);
        ip = ip + 1;
        s_gp(ip, :) = [sigma(1, 1), sigma(2, 2), sigma(1, 2)];
    end
end