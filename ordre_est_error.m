function p1b=ordre_est_error(E)
n = length(E);
p1b = zeros (1,n-2);
for i=1:n-2
    p1b(i)= log2(E(i)/E(i+1));
end
end
