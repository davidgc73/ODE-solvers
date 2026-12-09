function [y, evalfun] = trapz_fp(fun, x, y0, itmax, tol)
    m = length(y0);
    n = length(x);
    y = zeros(m,length(x)); 
    y(:,1) = y0; 
    evalfun = 0;

    for i = 1:n-1
        h = x(i+1) - x(i);
        f0 = fun(x(i), y(:, i));
        evalfun = evalfun + 1;

        z0 = y(:, i);  % Initial aproximation: y_n
        er = 2 * tol;
        iter = 0;


        % y_n+1 = y_n + h/2*[f(x_n,y_n) + f(x_n+1,y_n+1)]
        % y_n+1 = G(y_n+1), where
        % G(z) = h/2*[f(x_n,y_n) + f(x_n+1,z)] 
        % y_n+1 is a fixed point of G
        % We iterate z_k+1 = G(z_k), with z_0 = y_n
        % The iteration converges linearly (h*L)/2 < 1, where L is f's Lipschitz
        % constant (then G is a contraction)


        while iter < itmax && er > tol
            f1 = fun(x(i+1), z0);
            evalfun = evalfun + 1 ;

            z1 = y(:,i) + (h/2)*(f0+f1) ;
            er = norm(z1 - z0);

            z0 = z1;
            iter = iter + 1;
        end

        y(:, i+1) = z0;
    end
end
