function[nodes, elements] = mesh_H8(Lx, Ly, Lz, nx, ny, nz)
% parallelepipedo [0,Lx] x [0,Ly] x [0,Lz] diviso in nx x ny x nz Hex8

xs = linspace(0, Lx, nx + 1);
ys = linspace(0, Ly, ny + 1);
zs = linspace(0, Lz, nz + 1);

idn = @(i, j, k) k*(nx + 1)*(ny + 1) + j*(nx + 1) + i + 1;     % numero del nodo (i, j, k)

nodes = zeros((nx + 1)*(ny + 1)*(nz + 1), 4);
for k = 0:nz
    for j = 0:ny
        for i = 0:nx
            nodes(idn(i, j, k), :) = [idn(i, j, k), xs(i + 1), ys(j + 1), zs(k + 1)];
        end
    end
end

elements = zeros(nx*ny*nz, 10);
for k = 0:nz-1
    for j = 0:ny-1
        for i = 0:nx-1
            e = k*nx*ny + j*nx + i + 1;
            elements(e, :) = [e, 1, idn(i, j, k), idn(i+1, j, k), idn(i+1, j+1, k), idn(i, j+1, k), ...      % faccia Z bassa
                              idn(i, j, k+1), idn(i+1, j, k+1), idn(i+1, j+1, k+1), idn(i, j+1, k+1)];      % faccia Z alta
        end
    end
end
