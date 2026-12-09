% Convergence order study for y'(x) = -2*x*y^2, x in [0,2], y(0) = 1
% Exact solution: y(x) = 1/(1+x^2)
clear; clc; close all;
fun = @(x,y)(-2*x*y^2);      
jac = @(x,y)(-4*x*y);      
y_exact = @(x)(1./(1+x.^2));  
a     = 0;
b     = 2;
y0    = 1;
itmax = 10;
tol   = 1e-10;
h     = [0.2 0.1 0.05 0.025 0.0125];
nh    = length(h);
names = {'Explicit Euler','Implicit Euler','Trapezoidal','AB2','BDF2','RK4'};
nm    = length(names);
E     = zeros(nm,nh);     % max error at the nodes, per method and step
NE    = zeros(nm,nh);     % function evaluations
for i = 1:nh
    x  = a:h(i):b;
    ye = y_exact(x);
    [y1, NE(1,i)] = euler_e(fun, x, y0);
    [y2, NE(2,i)] = euler_i(fun, jac, x, y0, itmax, tol);
    [y3, NE(3,i)] = trapz_new(fun, jac, x, y0, itmax, tol);
    [y4, NE(4,i)] = ab2_new(fun, x, y0);
    [y5, NE(5,i)] = bdf2_new(fun, jac, x, y0, itmax, tol);
    [y6, NE(6,i)] = rk4(fun, x, y0);
    E(:,i) = [max(abs(ye - y1)); max(abs(ye - y2)); max(abs(ye - y3)); ...
              max(abs(ye - y4)); max(abs(ye - y5)); max(abs(ye - y6))];
end
% Order = slope of the line log(E) = p*log(h) + c
p = zeros(nm,2);
for k = 1:nm
    p(k,:) = polyfit(log(h), log(E(k,:)), 1);
end
fprintf('  %-18s  %-12s  %-12s\n', 'Method', 'Order', 'Max. error (min h)');
fprintf('  %s\n', repmat('-', 1, 46));
for k = 1:nm
    fprintf('  %-18s  %-12.3f  %-12.4e\n', names{k}, p(k,1), E(k,end));
end
fprintf('\n');
fprintf('  %-18s  %-12s\n', 'Method', 'evalfun (min h)');
fprintf('  %s\n', repmat('-', 1, 34));
for k = 1:nm
    fprintf('  %-18s  %-12d\n', names{k}, NE(k,end));
end
fprintf('\n');
% Figure 1: errors and fitted lines in log-log scale
col = lines(nm);
mk  = {'o','s','^','d','v','p'};
leg = cell(1,nm);
hdl = zeros(1,nm);          
figure(1)
for k = 1:nm
    hdl(k) = loglog(h, E(k,:), mk{k}, 'Color', col(k,:), 'MarkerFaceColor', col(k,:));
    hold on
    loglog(h, exp(polyval(p(k,:), log(h))), '-', 'Color', col(k,:), 'HandleVisibility', 'off');
    leg{k} = sprintf('%s (p = %.2f)', names{k}, p(k,1));
end
legend(hdl, leg, 'Location', 'southeast')
grid on
xlabel('h'); ylabel('Max. error');
title('Convergence order')
% Figure 2: numerical solutions with a coarse step against the exact one
hp = 0.2;
x  = a:hp:b;
xx = linspace(a, b, 400);
y1 = euler_e(fun, x, y0);
y2 = euler_i(fun, jac, x, y0, itmax, tol);
y3 = trapz_new(fun, jac, x, y0, itmax, tol);
y4 = ab2_new(fun, x, y0);
y5 = bdf2_new(fun, jac, x, y0, itmax, tol);
y6 = rk4(fun, x, y0);
figure(2)
plot(xx, y_exact(xx), 'k', 'LineWidth', 2)
hold on
plot(x, y1, '-o', 'Color', col(1,:))
plot(x, y2, '-s', 'Color', col(2,:))
plot(x, y3, '-^', 'Color', col(3,:))
plot(x, y4, '-d', 'Color', col(4,:))
plot(x, y5, '-v', 'Color', col(5,:))
plot(x, y6, '-p', 'Color', col(6,:))
legend([{'Exact'}, names], 'Location', 'northeast')
grid on
xlabel('x'); ylabel('y');
title(sprintf('Numerical solutions with h = %g', hp))