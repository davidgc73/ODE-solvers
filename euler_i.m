function [y, evalfun] = euler_i(fun, jac, x, y0, itmax, tol)

N = length(x)-1;           
m = length(y0);            
y = zeros(m,N+1);          
y(:,1)  = y0;              
evalfun = 0;

for n = 1:N
    h    = x(n+1) - x(n); 
    xnew = x(n+1);         

    % Newton's iteration for solving: 
    %   F(z) = z - y(:,n) - h * fun(xnew, z) = 0
    % with Jacobian with respect to z:  F'(z) = n - h * jac(xnew, z)
    % Initial value for the iteration: z = y(:,n)
    % F'(z(k))(z(k)-z(k+1))=F(z(k))

    z = y(:,n);
    F = @(t) (t-y(:,n)-h*fun(xnew,t));

    for k = 1:itmax
        Jmat = eye(m)-h*jac(xnew,z); 
        dz   = -Jmat\(F(z));
        z    = z + dz;
        evalfun = evalfun+1;
        if norm(dz) < tol
            break
        end
    end

    y(:,n+1) = z;
end

