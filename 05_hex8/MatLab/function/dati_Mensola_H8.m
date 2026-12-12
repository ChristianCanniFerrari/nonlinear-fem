function[nodes, elements, bc, loads, kc, materials] = dati_Mensola_H8(L, b, h, nx, ny, nz, E, nu, P)
% mensola [0,L] x [0,b] x [0,h] (larghezza b lungo Y, altezza h lungo Z), incastrata in X = 0,
% carico P verso -Z distribuito sulla faccia X = L

[nodes, elements] = mesh_H8(L, b, h, nx, ny, nz);

incastro = nodes(abs(nodes(:, 2)) < 1e-9, 1);
ni = numel(incastro);
bc = [incastro, ones(ni, 3), zeros(ni, 3)];

% pesi nodali della faccia di punta (funzioni bilineari): 1/2 sui bordi, 1 all'interno
wy = ones(ny + 1, 1);  wy([1 end]) = 0.5;  wy = wy/sum(wy);
wz = ones(nz + 1, 1);  wz([1 end]) = 0.5;  wz = wz/sum(wz);

idn = @(i, j, k) k*(nx + 1)*(ny + 1) + j*(nx + 1) + i + 1;
loads = zeros((ny + 1)*(nz + 1), 4);
r = 0;
for k = 0:nz
    for j = 0:ny
        r = r + 1;
        loads(r, :) = [idn(nx, j, k), 0, 0, -P * wy(j + 1) * wz(k + 1)];
    end
end

kc = [1  0  0  0];                         % nessuna molla
materials = [1  E  nu];
