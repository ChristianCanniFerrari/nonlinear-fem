function[nodes, elements] = estrudi_Q4(nodes2, elements2, t)
% strato di Hex8 di spessore t da una mesh di Quad4:
% il nodo n diventa il nodo n (Z = 0) e il nodo n + nnod2 (Z = t)

nnod2 = size(nodes2, 1);

nodes = [nodes2(:, 1),          nodes2(:, 2:3),  zeros(nnod2, 1)
         nodes2(:, 1) + nnod2,  nodes2(:, 2:3),  t * ones(nnod2, 1)];

elements = [elements2(:, 1:6), elements2(:, 3:6) + nnod2];
