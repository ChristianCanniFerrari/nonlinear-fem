function[B] = matrice_B_H8(dN_dx)
% matrice B 6 x 24, deformazioni [e11 e22 e33 2e12 2e13 2e23]
% dN_dx: 3 x 8, colonne = gradienti delle funzioni di forma

B = zeros(6, 24);
B(1, 1:3:22) = dN_dx(1, :);
B(2, 2:3:23) = dN_dx(2, :);
B(3, 3:3:24) = dN_dx(3, :);
B(4, 1:3:22) = dN_dx(2, :);   B(4, 2:3:23) = dN_dx(1, :);
B(5, 1:3:22) = dN_dx(3, :);   B(5, 3:3:24) = dN_dx(1, :);
B(6, 2:3:23) = dN_dx(3, :);   B(6, 3:3:24) = dN_dx(2, :);
