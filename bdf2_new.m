function [y, evalfun] = bdf2_new(fun, Jfun, x, y0, itmax, tol)
    m=length(y0);
    y = zeros(m,length(x)); 
    y(:,1) = y0;     
    % First step with the trapezoidal rule to get y_1 (order 2)
    [ys, evalfun] = trapz_new(fun, Jfun, x(1:2), y0, itmax, tol);
    y(:,2) = ys(:,2);
    for i = 2:length(x)-1
        h = x(i+1) - x(i);
        z0 = y(:,i);  % Initial approximation: y_n
        er = 2*tol;
        iter = 0;
        % Solve F(z) = z - (4/3)*y_n + (1/3)*y_{n-1} - (2h/3)*f(x_{n+1}, z) = 0
        % F'(z) = I - (2h/3)*J(x_{n+1}, z), using Newton's method.
        while iter < itmax && er > tol
            f1 = fun(x(i+1), z0);
            evalfun = evalfun + 1;
            F  = z0 - (4/3)*y(:,i) + (1/3)*y(:,i-1) - (2*h/3)*f1;
            JF = eye(m) - (2*h/3)*Jfun(x(i+1),z0);
            dz = -JF\F;
            z1 = z0 + dz;
            er = norm(dz);
            z0 = z1;
            iter = iter + 1;
        end
        y(:, i+1) = z0;
    end
end