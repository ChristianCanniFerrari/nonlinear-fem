function[s_gp, J_gp] = tensioni_H8_NL(info_el, gp, coord_el, coord_el_def)
% tensioni di Cauchy [s11 s22 s33 s12 s13 s23] e J = det F nei punti di Gauss (una riga per punto)

E = info_el(1);
nu = info_el(2);
lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));

ngauss = length(gp);
s_gp = zeros(ngauss^3, 6);
J_gp = zeros(ngauss^3, 1);
ip = 0;

for ig = 1:ngauss
    for jg = 1:ngauss
        for kg = 1:ngauss
            [~, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));
            dN_dX = (dN_dxi * coord_el)\dN_dxi;

            F = coord_el_def' * dN_dX';
            detF = det(F);
            sigma = mu/detF * (F * F' - eye(3)) + lambda/detF * log(detF) * eye(3);
            ip = ip + 1;
            s_gp(ip, :) = [sigma(1, 1), sigma(2, 2), sigma(3, 3), sigma(1, 2), sigma(1, 3), sigma(2, 3)];
            J_gp(ip) = detF;
        end
    end
end
