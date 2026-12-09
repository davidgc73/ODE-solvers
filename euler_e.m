function [y, evalfun] = euler_e(fun, x, y0)
N = length(x)-1;
m = length(y0);
y = zeros(m,N+1);
y(:,1) = y0;

for i=2:N+1
    h = x(i)-x(i-1);
    y(:,i) = y(:,i-1) + h*fun(x(i-1),y(:,i-1));
end

evalfun = N;

end
