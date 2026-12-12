function[nodes, elements, bc, loads, kc, materials] = dati_Flessione_H8(Lx, Ly, L_mesh, t, q_star, E, nu)
% Trave in flessione pura come strato di Hex8 (deformazione piana): stessi dati del Gen_File_Trave_H8,
% ma restituiti come matrici invece che scritti su file, per poter cambiare la mesh dentro un ciclo.
%   Lx, Ly  : lunghezza e altezza della trave
%   L_mesh  : lato degli elementi
%   t       : spessore dello strato (direzione Z)
%   q_star  : valore massimo del carico lineare sul bordo destro, q(y) = q_star (y - Ly/2)/(Ly/2)
%   E, nu   : materiale

%% 1. Numero di suddivisioni
nx = round(Lx/L_mesh);                 % numero di elementi lungo X
ny = round(Ly/L_mesh);                 % numero di elementi lungo Y

%% 2. Nodi del Quad4 (griglia strutturata)
x_vec = linspace(0, Lx, nx + 1);       % coordinate X delle colonne di nodi
y_vec = linspace(0, Ly, ny + 1);       % coordinate Y delle righe di nodi
[X, Y] = meshgrid(x_vec, y_vec);       % griglia: righe = Y, colonne = X
nodes_coords = [X(:), Y(:)];           % letta per colonne: prima tutti i nodi di una colonna (Y), poi la colonna dopo
nnod2 = size(nodes_coords, 1);         % numero di nodi del Quad4
nodes2 = [(1:nnod2)', nodes_coords];   % matrice nodi 2D: [ID, X, Y]

%% 3. Elementi del Quad4 (numerazione antioraria)
nel = nx * ny;                         % numero di elementi
connet = zeros(nel, 4);                % connettivita' 2D
el_id = 1;                             % contatore degli elementi
for c = 1:nx                           % ciclo sulle colonne di elementi
    for r = 1:ny                       % ciclo sulle righe di elementi
        n1 = r + (c - 1) * (ny + 1);   % nodo in basso a sinistra
        n2 = r + c * (ny + 1);         % nodo in basso a destra
        n3 = r + 1 + c * (ny + 1);     % nodo in alto a destra
        n4 = r + 1 + (c - 1) * (ny + 1);   % nodo in alto a sinistra
        connet(el_id, :) = [n1, n2, n3, n4];   % salva i 4 nodi dell'elemento
        el_id = el_id + 1;             % elemento successivo
    end
end
elements2 = [(1:nel)', ones(nel, 1), connet];   % matrice elementi 2D: [ID, materiale, n1 ... n4]

%% 4. Strato di Hex8
[nodes, elements] = estrudi_Q4(nodes2, elements2, t);   % nodo n -> n (Z = 0) e n + nnod2 (Z = t)
nnod = size(nodes, 1);                 % numero di nodi del Hex8 (il doppio del Quad4)

%% 5. Carichi: q(y) lineare sul bordo destro (flessione pura)
tol = 1e-5;                                            % tolleranza per riconoscere i nodi
nodi_dx_idx = find(abs(nodes_coords(:, 1) - Lx) < tol);   % nodi 2D sul bordo X = Lx
[y_dx, sort_idx] = sort(nodes_coords(nodi_dx_idx, 2));    % le loro Y, in ordine crescente
nodi_dx = nodi_dx_idx(sort_idx);                       % nodi del bordo ordinati dal basso verso l'alto

Fx = zeros(length(nodi_dx), 1);                        % forze nodali in X
q_fun = @(y) q_star * ((y - Ly/2)/(Ly/2));             % carico lineare: -q_star in basso, +q_star in alto

for i = 1:(length(nodi_dx) - 1)                        % ciclo sui lati del bordo destro
    y1 = y_dx(i);                                      % Y del primo nodo del lato
    y2 = y_dx(i + 1);                                  % Y del secondo nodo del lato
    Lel = y2 - y1;                                     % lunghezza del lato
    q1 = q_fun(y1);                                    % carico nel primo nodo
    q2 = q_fun(y2);                                    % carico nel secondo nodo
    Fx(i) = Fx(i) + Lel/6 * (2*q1 + q2);               % forza consistente al primo nodo (carico lineare sul lato)
    Fx(i + 1) = Fx(i + 1) + Lel/6 * (q1 + 2*q2);       % forza consistente al secondo nodo
end

nl = length(nodi_dx);                                  % numero di nodi caricati per faccia
loads = [nodi_dx,          t * Fx/2, zeros(nl, 1), zeros(nl, 1)    % meta' sulla faccia Z = 0
         nodi_dx + nnod2,  t * Fx/2, zeros(nl, 1), zeros(nl, 1)];  % meta' sulla faccia Z = t

%% 6. Vincoli: [n, fx, fy, fz, ux, uy, uz]
bc = [(1:nnod)', zeros(nnod, 2), ones(nnod, 1), zeros(nnod, 3)];   % u_z = 0 in tutti i nodi (deformazione piana)
bc(abs(nodes(:, 2)) < tol, 2) = 1;                                 % u_x = 0 sul bordo X = 0
origine = abs(nodes(:, 2)) < tol & abs(nodes(:, 3)) < tol;         % i due nodi in (0, 0, 0) e (0, 0, t)
bc(origine, 3) = 1;                                                % u_y = 0 nell'origine (toglie la traslazione in Y)

%% 7. Molle e materiale
kc = [1, 0, 0, 0];                     % nessuna molla
materials = [1, E, nu];                % [ID, E, nu]
