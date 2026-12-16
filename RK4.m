function [tps, sol] = RK4(f, t0, tf, y0, N, p)

T = tf - t0;
h = T / N;
d = numel(y0);

tps = zeros(N + 1, 1);
sol = zeros(N + 1, d);

tps(1) = t0;
sol(1, :) = y0(:).';

for n = 1:N
    tps(n + 1) = tps(n) + h;

    y_actual = sol(n, :).';

    p1 = f(tps(n), y_actual, p);
    p2 = f(tps(n) + h/2, y_actual + h/2 * p1, p);
    p3 = f(tps(n) + h/2, y_actual + h/2 * p2, p);
    p4 = f(tps(n) + h, y_actual + h * p3, p);

    y_siguiente = y_actual + h/6 * (p1 + 2*p2 + 2*p3 + p4);

    sol(n + 1, :) = y_siguiente.';
end

end