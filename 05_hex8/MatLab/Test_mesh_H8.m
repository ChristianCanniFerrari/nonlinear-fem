clear; clc;
addpath('function');

%% Passo 0: controllo dei generatori di mesh Hex8
[gp, gw] = Gauss(-1, 1, 2);

%% 1. Parallelepipedo 3 x 1 x 0.5 diviso in 6 x 2 x 2 elementi
Lx = 3;  Ly = 1;  Lz = 0.5;  nx = 6;  ny = 2;  nz = 2;
[nodes, elements] = mesh_H8(Lx, Ly, Lz, nx, ny, nz);
[vol, detJ_min] = controlla_mesh_H8(nodes, elements, gp, gw);

fprintf('1. Parallelepipedo %g x %g x %g, mesh %d x %d x %d\n', Lx, Ly, Lz, nx, ny, nz);
fprintf('   nodi %d (atteso %d), elementi %d (atteso %d)\n', size(nodes, 1), (nx+1)*(ny+1)*(nz+1), size(elements, 1), nx*ny*nz);
fprintf('   nodi dell''elemento 1: %s\n', mat2str(elements(1, 3:10)));
disp('   loro coordinate:');
disp(nodes(elements(1, 3:10), 2:4));
fprintf('   volume totale %.6f (atteso %.6f)\n', sum(vol), Lx*Ly*Lz);
fprintf('   det J minimo %.6e, atteso (hx*hy*hz)/8 = %.6e\n', min(detJ_min), (Lx/nx)*(Ly/ny)*(Lz/nz)/8);

%% 2. Strato estruso dalla mesh 2D del patch test (4 Quad4 distorti in [0,1]x[0,1])
nodes2 = [1  0     0
          2  0.45  0
          3  1     0
          4  0     0.55
          5  0.4   0.6
          6  1     0.45
          7  0     1
          8  0.6   1
          9  1     1];
elements2 = [1  1  1  2  5  4
             2  1  2  3  6  5
             3  1  4  5  8  7
             4  1  5  6  9  8];
t = 0.2;
[nodes, elements] = estrudi_Q4(nodes2, elements2, t);
[vol, detJ_min] = controlla_mesh_H8(nodes, elements, gp, gw);

fprintf('\n2. Patch 2D estruso con spessore t = %g\n', t);
fprintf('   nodi %d, elementi %d\n', size(nodes, 1), size(elements, 1));
fprintf('   elemento 1: %s\n', mat2str(elements(1, :)));
fprintf('   volume totale %.6f (atteso area*t = %.6f)\n', sum(vol), 1*t);
fprintf('   det J minimo per elemento: %s\n', mat2str(detJ_min', 5));

%% 3. Che cosa succede con una numerazione sbagliata (faccia inferiore in senso orario)
elements_err = elements;
elements_err(1, 3:10) = elements(1, [6 5 4 3 10 9 8 7]);
[vol, detJ_min] = controlla_mesh_H8(nodes, elements_err, gp, gw);

fprintf('\n3. Elemento 1 numerato in senso orario\n');
fprintf('   volume dell''elemento 1 %.6f, det J minimo %.6e  -> negativo: numerazione da correggere\n', vol(1), detJ_min(1));
fprintf('   elementi con det J <= 0: %s\n', mat2str(find(detJ_min <= 0)'));
