function [tps, sol] = EulerExplicite(f, t0, tf, y0, N, p)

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
    pendiente = f(tps(n), y_actual, p);

    sol(n + 1, :) = sol(n, :) + h * pendiente(:).';
end

end