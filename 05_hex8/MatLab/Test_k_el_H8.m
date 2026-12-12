clear; clc;
addpath('function');

%% Passo 1: controlli sull'elemento Hex8 lineare
[gp, gw] = Gauss(-1, 1, 2);
E = 1000;  nu = 0.3;
info_el = [E, nu];
lambda = (E * nu)/((1 + nu) * (1 - 2 * nu));
mu = E/(2 * (1 + nu));
C = lambda * [ones(3) zeros(3); zeros(3, 6)] + mu * diag([2 2 2 1 1 1]);

%% Due elementi: cubo unitario ed esaedro distorto (nodi nell'ordine della Figura 1)
cubo = [0 0 0;  1 0 0;  1 1 0;  0 1 0
        0 0 1;  1 0 1;  1 1 1;  0 1 1];
distorto = [ 0     0     0
             2.2   0.1  -0.1
             2.0   1.3   0.2
            -0.2   1.1   0
             0.1  -0.2   0.9
             2.1   0     1.2
             2.3   1.4   1.0
             0     1.2   1.1];
nomi = {'cubo unitario', 'esaedro distorto'};
coord = {cubo, distorto};

for n = 1:2
    fprintf('=== %s\n', nomi{n});
    X = coord{n};

    % a) volume: con b = (1, 0, 0) la somma delle forze in x e' l'integrale di 1 sul volume
    [k_el, f_el] = k_el_H8(info_el, 1, 0, 0, gp, gw, X);
    V = sum(f_el(1:3:end));
    fprintf('a) volume = %.6f\n', V);

    % b) simmetria
    fprintf('b) simmetria: |K - K^T|/|K| = %.1e\n', norm(k_el - k_el')/norm(k_el));

    % c) autovalori nulli = moti rigidi
    ev = sort(abs(eig(k_el)));
    fprintf('c) autovalori nulli: %d   (i primi 7: %s)\n', sum(ev < 1e-10*ev(end)), mat2str(ev(1:7)', 3));

    % d) moti rigidi: 3 traslazioni e 3 rotazioni infinitesime u = W X, W antisimmetrica
    W = {[0 -1 0; 1 0 0; 0 0 0], ...         % attorno a z
         [0 0 1; 0 0 0; -1 0 0], ...         % attorno a y
         [0 0 0; 0 0 -1; 0 1 0]};            % attorno a x
    res = zeros(1, 6);
    for i = 1:3
        u_t = repmat(double((1:3) == i)', 8, 1);   % traslazione nella direzione i
        res(i) = norm(k_el * u_t);
        u_r = reshape((X * W{i}')', [], 1);  % u_a = W X_a
        res(3 + i) = norm(k_el * u_r);
    end
    fprintf('d) |K u| per i 6 moti rigidi: %s\n', mat2str(res, 2));

    % e) deformazione costante: u = G X  ->  u^T K u = eps^T C eps V
    G = [1 2 0.5; -0.3 0.7 1.1; 0.4 -0.8 0.2] * 1e-3;
    u = reshape((X * G')', [], 1);
    eps_v = [G(1,1); G(2,2); G(3,3); G(1,2) + G(2,1); G(1,3) + G(3,1); G(2,3) + G(3,2)];
    fprintf('e) deformazione costante: u^T K u = %.10e,  eps^T C eps V = %.10e\n\n', u' * k_el * u, eps_v' * C * eps_v * V);
end

%% f) Confronto con il Quad4 in deformazione piana
%  un Quad4 estruso con spessore t, spostamenti uguali sulle due facce e u_z = 0:  T^T K_H8 T = t K_Q4
nodes2 = [1  0     0
          2  2.2   0.1
          3  2.0   1.3
          4 -0.2   1.1];
elements2 = [1  1  1  2  3  4];
t = 0.3;
[nodes3, elements3] = estrudi_Q4(nodes2, elements2, t);

k_Q4 = k_el_Q_4(info_el, 0, 0, gp, gw, nodes2(:, 2:3));
k_H8 = k_el_H8(info_el, 0, 0, 0, gp, gw, nodes3(elements3(1, 3:10), 2:4));

T = zeros(24, 8);                            % u_H8 = T u_Q4
for a = 1:4
    for c = 1:2
        T(3*(a - 1) + c, 2*(a - 1) + c) = 1; % nodo a sulla faccia Z = 0
        T(3*(a + 3) + c, 2*(a - 1) + c) = 1; % nodo a + 4 sulla faccia Z = t
    end
end
fprintf('f) Quad4 estruso: |T^T K_H8 T - t K_Q4| / |t K_Q4| = %.1e\n', norm(T' * k_H8 * T - t * k_Q4)/norm(t * k_Q4));
