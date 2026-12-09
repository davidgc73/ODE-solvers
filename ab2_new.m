function [y, evalfun] = ab2_new(fun, x, y0)
    m=length(y0);
    y = zeros(m,length(x)); 
    y(:,1) = y0;     
    % First step with explicit Euler to get y_1
    h = x(2) - x(1);
    f0 = fun(x(1), y(:,1));
    evalfun = 1;
    y(:,2) = y(:,1) + h*f0;
    fprev = f0;  % f(x_{n-1}, y_{n-1})
    for i = 2:length(x)-1
        h = x(i+1) - x(i);
        fcur = fun(x(i), y(:,i));
        evalfun = evalfun + 1;
        y(:,i+1) = y(:,i) + (h/2)*(3*fcur - fprev);
        fprev = fcur;
    end
end