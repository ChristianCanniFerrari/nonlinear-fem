out_dir = 'Es_Mensola_NL';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

L = 10;  h = 1;  nx = 80;  ny = 4;
E = 1e4;
nu = 0;            

xs = linspace(0, L, nx + 1);  ys = linspace(-h/2, h/2, ny + 1);
idn = @(i, j) j*(nx + 1) + i + 1;            

nodes = zeros((nx + 1)*(ny + 1), 3);
for j = 0:ny
    for i = 0:nx
        nodes(idn(i, j), :) = [idn(i, j), xs(i + 1), ys(j + 1)];
    end
end
writematrix(nodes, fullfile(out_dir, 'nodes_Mensola_NL.txt'), 'Delimiter', ' ');

elements = zeros(nx*ny, 6);
for j = 0:ny-1
    for i = 0:nx-1
        e = j*nx + i + 1;
        elements(e, :) = [e, 1, idn(i, j), idn(i+1, j), idn(i+1, j+1), idn(i, j+1)];
    end
end
writematrix(elements, fullfile(out_dir, 'elements_Mensola_NL.txt'), 'Delimiter', ' ');

incastro = idn(0, 0:ny)';
bc = [incastro, ones(ny + 1, 1), ones(ny + 1, 1), zeros(ny + 1, 1), zeros(ny + 1, 1)];
writematrix(bc, fullfile(out_dir, 'bc_Mensola_NL.txt'), 'Delimiter', ' ');

EI = E*h^3/12;  Pref = EI/L^2;                  % lam = P*L^2/EI
w = ones(ny + 1, 1);  w([1 end]) = 0.5;  w = w/sum(w);
punta = idn(nx, 0:ny)';
loads = [punta, zeros(ny + 1, 1), -Pref*w];
writematrix(loads, fullfile(out_dir, 'loads_Mensola_NL.txt'), 'Delimiter', ' ');

kc = [1   0   0];                               % nessuna molla
writematrix(kc, fullfile(out_dir, 'kc_Mensola_NL.txt'), 'Delimiter', ' ');

materials = [1  E  nu];
writematrix(materials, fullfile(out_dir, 'materials_Mensola_NL.txt'), 'Delimiter', ' ');
