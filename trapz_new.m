function [y, evalfun] = trapz_new(fun, Jfun, x, y0, itmax, tol)
    m=length(y0);
    y = zeros(m,length(x)); 
    y(:,1) = y0;     
    evalfun = 0;

    for i = 1:length(x)-1
        h = x(i+1) - x(i);
        f0 = fun(x(i), y(:,i));
        evalfun = evalfun + 1;

        z0 = y(:,i);  % Initial approximation: y_n
        er = 2*tol;
        iter = 0;

        % In each step we have to solve the nonlinear equation F(z) = 0,
        % where F(z)  = z - y_n - (h/2)*( f(x_n, y_n) + f(x_{n+1}, z) ).
        % F'(z) = I - (h/2)*J(x_{n+1}, z)
        % Using Newton's method,  z_{k+1} = z_k - F'(z_k)^{-1} F(z_k),
        % with initial approximation z_0 = y_n.

        while iter < itmax && er > tol
            f1 = fun(x(i+1), z0);
            evalfun = evalfun + 1;

            F  = z0 - y(:,i) - (h/2)*(f0 + f1);      % F(z0)
            JF = eye(m) - (h/2)*Jfun(x(i+1),z0);    % F'(z0)

            dz = -JF\F;                              % Newton: -F/F'
            z1 = z0 + dz;
            er = norm(dz);

            z0 = z1;
            iter = iter + 1;
        end
        y(:, i+1) = z0;
    end
end
