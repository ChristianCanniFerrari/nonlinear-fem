% Dati dell'esercizio Mio_20 per il Quad4 non lineare
out_dir = 'Es_Mio_20_NL';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

E = 10e3;
nu = 0.3;         
F = 10e3;
L = 2;
q = 1e3;
kc = 2000;
delta = 0.01;

nodes = [1       0        0
         2       L        0
         3     2*L        0
         4     3*L        0
         5       0        L
         6       L        L
         7     2*L        L
         8     3*L        L
         9     2*L      2*L
         10    3*L      2*L
         11    4*L      2*L
         12    5*L      2*L
         13    2*L      3*L
         14    3*L      3*L
         15    4*L      3*L
         16    5*L      3*L];
writematrix(nodes, fullfile(out_dir, 'nodes_Mio_20_NL.txt'), 'Delimiter', ' ');

elements = [1    1      1      2      6      5
            2    1      2      3      7      6
            3    1      3      4      8      7
            4    1      7      8      10     9
            5    1      9      10     14     13
            6    1      10     11     15     14
            7    1      11     12     16     15];
writematrix(elements, fullfile(out_dir, 'elements_Mio_20_NL.txt'), 'Delimiter', ' ');

bc = [1     1   1    0    -delta
      5     1   1    0       0];
writematrix(bc, fullfile(out_dir, 'bc_Mio_20_NL.txt'), 'Delimiter', ' ');

loads = [13       0        (q*L)/2
         14       0         q*L
         15       0         q*L
         16       0         (q*L)/2];
writematrix(loads, fullfile(out_dir, 'loads_Mio_20_NL.txt'), 'Delimiter', ' ');

kc = [11    0    kc
      12    0    kc];
writematrix(kc, fullfile(out_dir, 'kc_Mio_20_NL.txt'), 'Delimiter', ' ');

materials = [1  E  nu];
writematrix(materials, fullfile(out_dir, 'materials_Mio_20_NL.txt'), 'Delimiter', ' ');
