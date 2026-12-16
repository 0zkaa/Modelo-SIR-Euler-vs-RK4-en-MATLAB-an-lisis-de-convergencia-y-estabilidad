function [t,y]=eulerex_vectorial(f,ta,y0,n)

m=length(y0);

t0=ta(1);
T=ta(2);

h=(T-t0)/n;

t=zeros(n+1,1);
y=zeros(m,n+1);

y(:,1)=y0;
t(1)=t0;

for i=1:n
    t(i+1)=t(i)+h;
    y(:,i+1)=y(:,i)+h.*f(y(:,i),t(i));
end