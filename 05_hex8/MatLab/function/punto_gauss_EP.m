function[sigma_d, D_d, invCp_n, ep_n] = punto_gauss_EP(F, invCp, ep, mu, H, ty0)
% Punto di Gauss elastoplastico: Hencky + Von Mises con incrudimento isotropo lineare (Bonet Box 7.1)
%   F      : gradiente di deformazione attuale F_n+1
%   invCp  : C_p^-1 del passo convergente n (variabile di stato)
%   ep     : deformazione plastica equivalente del passo n (variabile di stato)
%   sigma_d: tensione di Cauchy deviatorica sigma' (3 x 3)
%   D_d    : modulo tangente deviatorico c^ in Voigt (6 x 6), ordine 11 22 33 12 13 23
%   invCp_n, ep_n: stato aggiornato (da salvare solo quando l'incremento e' converso)

detF = det(F);                                  % J = det F
lnJ = log(detF);                                % ln J

%% 1. Stato di prova (7.41): b_e^trial = F C_p^-1 F^T e direzioni principali
be_tr = F * invCp * F';                         % b_e di prova
be_tr = (be_tr + be_tr')/2;                     % simmetrizza (toglie gli errori di arrotondamento)
[n, L] = eig(be_tr);                            % colonne di n = direzioni principali n_alpha
lam2 = diag(L);                                 % autovalori = (lambda_e^trial)^2
le = 0.5 * log(lam2);                           % ln lambda_e^trial

%% 2. Tensione deviatorica di prova (7.43): tau'_aa = 2 mu ln lambda_e - 2/3 mu ln J
tau = 2 * mu * le - 2 * mu/3 * lnJ;             % tre tensioni principali di Kirchhoff (deviatoriche)
N = norm(tau);                                  % ||tau'^trial||

%% 3. Controllo di snervamento (7.20): f = sqrt(3/2) ||tau'|| - (ty0 + H ep)
f = sqrt(3/2) * N - (ty0 + H * ep);             % funzione di snervamento con la tensione di prova
cab = 2 * mu * eye(3) - 2 * mu/3 * ones(3);     % c_ab elastico (7.64): 2 mu delta_ab - 2/3 mu

%% 4. Return mapping radiale (7.54)-(7.61) e c_ab algoritmico (7.67)
if f > 0                                        % passo plastico
    dg = f/(3 * mu + H);                        % moltiplicatore plastico incrementale (7.59)
    nu = tau/(sqrt(2/3) * N);                   % direzione del flusso (7.54)
    a = 2 * mu * dg/(sqrt(2/3) * N);            % riduzione radiale della tensione
    tau = (1 - a) * tau;                        % tau' aggiornata (7.60)
    le = le - dg * nu;                          % ln lambda_e aggiornati (7.45)
    b = 2 * mu/(3 * mu + H) - 2 * mu * sqrt(2/3) * dg/N;   % coefficiente del termine in nu nu (7.67)
    cab = (1 - a) * cab - 2 * mu * b * (nu * nu');         % c_ab algoritmico (7.67)
else                                            % passo elastico
    dg = 0;                                     % nessuna nuova deformazione plastica
end

%% 5. Tensione di Cauchy deviatorica (6.81): sigma' = sum s_a n_a n_a^T
s = tau/detF;                                   % tensioni principali di Cauchy sigma'_aa = tau'_aa / J
sigma_d = n * diag(s) * n';                     % equivale a sum_a s_a n_a n_a^T

%% 6. Coefficienti del termine fuori diagonale della (7.62), con de l'Hopital se gli stretch sono uguali
coef = zeros(3);                                % coef(a, b) per a ~= b
for a = 1:3
    for b = 1:3
        if a ~= b
            if abs(lam2(a) - lam2(b)) > 1e-8 * max(lam2(a), lam2(b))     % stretch diversi
                coef(a, b) = (s(a) * lam2(b) - s(b) * lam2(a))/(lam2(a) - lam2(b));
            else                                                      % stretch uguali: limite (6.91)
                coef(a, b) = (cab(b, b) - cab(a, b))/(2 * detF) - s(a);
            end
        end
    end
end

%% 7. Modulo tangente deviatorico (7.62) in Voigt: D_IJ = c_ijkl con I = (ij), J = (kl)
VO = [1 1; 2 2; 3 3; 1 2; 1 3; 2 3];            % coppie di indici di Voigt
D_d = zeros(6);
for I = 1:6
    i = VO(I, 1);  j = VO(I, 2);                % indici della riga
    for Jv = 1:6
        k = VO(Jv, 1);  l = VO(Jv, 2);          % indici della colonna
        c = 0;
        for a = 1:3
            for b = 1:3
                c = c + cab(a, b)/detF * n(i, a) * n(j, a) * n(k, b) * n(l, b);   % sum c_ab/J eta_aabb
            end
            c = c - 2 * s(a) * n(i, a) * n(j, a) * n(k, a) * n(l, a);            % - sum 2 s_a eta_aaaa
            for b = 1:3
                if b ~= a
                    c = c + coef(a, b) * (n(i, a) * n(j, b) * n(k, a) * n(l, b) ...  % eta_abab
                                        + n(i, a) * n(j, b) * n(k, b) * n(l, a));    % eta_abba
                end
            end
        end
        D_d(I, Jv) = c;
    end
end

%% 8. Stato aggiornato (7.49)-(7.51)
be = n * diag(exp(2 * le)) * n';                % b_e con i lambda_e aggiornati, stesse direzioni
invCp_n = F\be/F';                              % C_p^-1 = F^-1 b_e F^-T
ep_n = ep + dg;                                 % deformazione plastica equivalente (7.58)
