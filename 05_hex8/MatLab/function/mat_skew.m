function[A] = mat_skew(a)
% matrice antisimmetrica del prodotto vettoriale:  a x v = [a]x * v

A = [  0    -a(3)   a(2)                           % riga 1: (a x v)_1 = a_2 v_3 - a_3 v_2
      a(3)    0    -a(1)                           % riga 2: (a x v)_2 = a_3 v_1 - a_1 v_3
     -a(2)   a(1)    0  ];                         % riga 3: (a x v)_3 = a_1 v_2 - a_2 v_1
