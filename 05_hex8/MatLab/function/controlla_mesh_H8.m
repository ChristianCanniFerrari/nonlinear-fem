function[vol, detJ_min] = controlla_mesh_H8(nodes, elements, gp, gw)
% volume di ogni elemento e minimo di det J nei punti di Gauss

nel = size(elements, 1);
ngauss = size(gw, 2);

vol = zeros(nel, 1);
detJ_min = inf(nel, 1);

for i = 1:nel
    coord_el = nodes(elements(i, 3:10), 2:4);
    for ig = 1:ngauss
        for jg = 1:ngauss
            for kg = 1:ngauss
                [~, dN_dxi] = forma_H8(gp(ig), gp(jg), gp(kg));
                detJ = det(dN_dxi * coord_el);
                vol(i) = vol(i) + gw(ig) * gw(jg) * gw(kg) * detJ;
                detJ_min(i) = min(detJ_min(i), detJ);
            end
        end
    end
end
