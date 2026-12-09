function [y, evalfun] = rk4(fun, x, y0)
    y = zeros(length(y0),length(x)); 
    y(:,1) = y0; 

    for i = 2:length(x)
        h = x(i)-x(i-1);
        x1_2 = x(i-1) + h/2;
        k1 = fun(x(i-1),y(:,i-1));
        k2 = fun(x1_2,y(:,i-1)+h/2*k1);
        k3 = fun(x1_2,y(:,i-1)+h/2*k2);
        k4 = fun(x(i-1)+h,y(:,i-1)+h*k3);
        y(:,i) = y(:,i-1) + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
    end
    evalfun = (length(x)-1)*4;
end