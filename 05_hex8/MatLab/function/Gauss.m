function[x, w] = Gauss(a, b, n)

m = (n + 1)/2;

xm = 0.5 * (b + a);
xl = 0.5 * (b - a);

xx = zeros(1, n);
ww = zeros(1, n);

for i = 1:m
    z = cos(pi * (i - 0.25)/(n + 0.5));

    while 1
        p1 = 1;
        p2 = 0;

        for j = 1:n
            p3 = p2;
            p2 = p1;
            p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3)/j;
        end
        pp = n * (z * p1 - p2)/(z*z -1);
        z1 = z;
        z = z1 - p1/pp;

        if (abs(z-z1) < eps), break, end
    end

    xx(i) = xm - xl*z;
    xx(n+1 - i) = xm + xl*z;

    ww(i) = 2 * xl / ((1 -z*z) * pp * pp);
    ww(n + 1 - i) = ww(i);
    
end

x = xx;
w = ww;

return