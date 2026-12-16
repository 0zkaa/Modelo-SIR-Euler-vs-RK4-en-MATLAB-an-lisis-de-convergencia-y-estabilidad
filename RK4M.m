function [t,y]=RK4M(y0, f, ta, n)
t0=ta(1);
T=ta(2);

h=(T-t0)/n;

t=zeros(n+1,1);
m = length (y0);
y=zeros(m,n+1);

y(:,1)=y0;
t(1)=t0;
for i = 2:n+1
    t(i) = t(i-1) + h;
    k1 = f(y(:,i-1),t(i-1));
    k2 = f(y(:,i-1)+h./2*k1,t(i-1)+h./2);
    k3 = f(y(:,i-1)+h./2*k2, t(i-1)+h./2);
    k4 = f(y(:,i-1)+h*k3, t(i-1)+h);
    y(:,i) = y(:,i-1) + h./6*(k1+2*k2+2*k3+k4);
end
end