%% Generazione dei file di input dei tralicci (Lezione 6)
%  nodes:    [nodo, x, y (, z)]            elements: [elemento, n1, n2, E, A]
%  bc:       [nodo, vincolo x, vincolo y (, z), u_x, u_y (, u_z)]   (1 = vincolato)
%  loads:    [nodo, F_x, F_y (, F_z)]       carico di riferimento: il carico applicato e' lam*F
clear; clc;
E = 210000; A = 1; t = 2;                       % N/mm^2, mm^2, distanza tra i correnti [mm]

%% Treppiede 3D
r = 100; h = 20;
nodes = [1, r, 0, 0; 2, r*cos(2*pi/3), r*sin(2*pi/3), 0; 3, r*cos(4*pi/3), r*sin(4*pi/3), 0; 4, 0, 0, h];
elements = [1, 1, 4, E, A; 2, 2, 4, E, A; 3, 3, 4, E, A];
bc = [(1:3)', ones(3, 3), zeros(3, 3)];
loads = [4, 2, 1, -100];                        % 100 N verso il basso + piccola parte orizzontale
scrivi('Treppiede', nodes, elements, bc, loads);

%% Mensola (esercizi 2 e 3): sezione i con nodi 2i-1 (y = -t/2) e 2i (y = +t/2)
Lt = 100; m = round(Lt/t);
nodes = zeros(2*(m+1), 3);
for i = 1:m+1
    nodes(2*i-1, :) = [2*i-1, (i-1)*t, -t/2];
    nodes(2*i, :)   = [2*i,   (i-1)*t,  t/2];
end
conn = zeros(0, 2);
for i = 1:m+1
    conn(end+1, :) = [2*i-1, 2*i];                                       %#ok<SAGROW> montante
end
for i = 1:m
    conn = [conn; 2*i-1, 2*i+1; 2*i, 2*i+2; 2*i-1, 2*i+2];               %#ok<AGROW> correnti, diagonale
end
elements = [(1:size(conn, 1))', conn, E*ones(size(conn, 1), 1), A*ones(size(conn, 1), 1)];
bc = [1, 1, 1, 0, 0; 2, 1, 1, 0, 0];            % incastro: entrambi i nodi della prima sezione
EI = E*2*A*(t/2)^2; nn = 2*(m+1);
Pref = EI/Lt^2;                                 % esercizio 2: lam = P*L^2/EI
scrivi('Mensola', nodes, elements, bc, [nn-1, 0, -Pref/2; nn, 0, -Pref/2]);
Pcr = pi^2*EI/(4*Lt^2);                         % esercizio 3: lam = P/Pcr
scrivi('Mensola_assiale', nodes, elements, bc, [nn-1, -Pcr/2, 0; nn, -Pcr/2, 0]);

%% Telaio a L (esercizio 4, Bonet par. 3.7.2): corrente esterno e interno, campi quadrati t x t
Lt = 120; a = 24; m = round(Lt/t);
Xo = [zeros(m+1, 1), (0:m)'*t; (1:m)'*t, Lt*ones(m, 1)];       % 2m+1 nodi esterni
Xi = [t*ones(m, 1), (0:m-1)'*t; (2:m)'*t, (Lt-t)*ones(m-1, 1)]; % 2m-1 nodi interni
no = size(Xo, 1); X = [Xo; Xi];
in = no + [1:m, m, m, m+1:2*m-1];               % nodo interno di fronte a ogni nodo esterno
conn = [(1:no-1)', (2:no)'; no+(1:2*m-2)', no+(2:2*m-1)'; (1:no)', in'];   % correnti e montanti
for k = 1:no-1
    if in(k+1) ~= in(k)
        conn(end+1, :) = [k, in(k+1)];                                    %#ok<SAGROW> diagonale
    end
end
nodes = [(1:size(X, 1))', X];
elements = [(1:size(conn, 1))', conn, E*ones(size(conn, 1), 1), A*ones(size(conn, 1), 1)];
bc = [1, 1, 1, 0, 0; no, 1, 1, 0, 0];           % cerniere in (0,0) e (Lt,Lt)
kF = m + 1 + round(a/t);                        % nodo esterno in (a, Lt)
scrivi('Telaio', nodes, elements, bc, [kF, 0, -100]);

function scrivi(nome, nodes, elements, bc, loads)
cartella = fullfile('dati', nome);
if ~exist(cartella, 'dir'), mkdir(cartella); end
writematrix(nodes,    fullfile(cartella, ['nodes_', nome, '.txt']), 'Delimiter', ' ');
writematrix(elements, fullfile(cartella, ['elements_', nome, '.txt']), 'Delimiter', ' ');
writematrix(bc,       fullfile(cartella, ['bc_', nome, '.txt']), 'Delimiter', ' ');
writematrix(loads,    fullfile(cartella, ['loads_', nome, '.txt']), 'Delimiter', ' ');
end
