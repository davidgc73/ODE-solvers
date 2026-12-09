% Stability on the Dahlquist test equation
%   y'(x) = lam*y,   x in [0,0.1],   y(0) = 1,   Re(lam) << 0
% Exact solution: y(x) = exp(lam*x), which decays to 0 very fast

clear; clc; close all;
lam = -1000;   % may also be complex with real part <<0, e.g. -1000 + 200i
T   = 0.1;
fun = @(x,y)(lam*y);      
jac = @(x,y)(lam);      
y_exact = @(x)(exp(lam*x));  
y0    = 1;
itmax = 10;
tol   = 1e-10;
h     = [0.01 0.005 0.0025 0.00125 0.0008 0.0004 0.0002];
nh    = length(h);
names = {'Explicit Euler','Implicit Euler','Trapezoidal','AB2','BDF2','RK4'};
nm    = length(names);

% Each method as a function of the grid x (only the solution is returned)

met = {@(x) euler_e(fun, x, y0), ...
       @(x) euler_i(fun, jac, x, y0, itmax, tol), ...
       @(x) trapz_new(fun, jac, x, y0, itmax, tol), ...
       @(x) ab2_new(fun, x, y0), ...
       @(x) bdf2_new(fun, jac, x, y0, itmax, tol), ...
       @(x) rk4(fun, x, y0)};

col = lines(nm);
mk  = {'o','s','^','d','v','p'};


% Figure 1: absolute stability regions in the complex plane z = h*lam
% (stable region in blue: |R(z)| < 1, or all roots of the characteristic polynomial in |zeta| < 1)

x1 = linspace(-6,6,500);
[X,Y] = meshgrid(x1,x1);
Z = X + 1i*Y;
R = cell(1,nm);
R{1} = abs(1+Z);
R{2} = abs(1./(1-Z));
R{3} = abs((1+Z/2)./(1-Z/2));

% AB2: zeta^2 - (1+3Z/2)*zeta + Z/2 = 0
d = sqrt((1+3*Z/2).^2 - 2*Z);
R{4} = max(abs((1+3*Z/2+d)/2), abs((1+3*Z/2-d)/2));

% BDF2: (1-2Z/3)*zeta^2 - (4/3)*zeta + 1/3 = 0
d = sqrt(16/9 - (4/3)*(1-2*Z/3));
R{5} = max(abs((4/3+d)./(2*(1-2*Z/3))), abs((4/3-d)./(2*(1-2*Z/3))));
R{6} = abs(1+Z+Z.^2/2+Z.^3/6+Z.^4/24);
figure(1)

for k = 1:nm
    subplot(2,3,k)
    imagesc(x1, x1, double(R{k} < 1))
    set(gca, 'YDir', 'normal')
    colormap([1 1 1; 0.6 0.8 1])
    hold on
    contour(X, Y, R{k}, [1 1], 'k');
    plot([-6 6], [0 0], 'k:');
    plot([0 0], [-6 6], 'k:');
    axis equal tight
    title(names{k})
    xlabel('Re(z)'); ylabel('Im(z)');
end

% |y(T)| for each method and step size (the exact value exp(lam*T) is ~0)
Y_T = zeros(nm,nh);

for i = 1:nh
    x = 0:h(i):T;
    for k = 1:nm
        y = met{k}(x);
        Y_T(k,i) = abs(y(end));
        if isnan(Y_T(k,i))
            Y_T(k,i) = Inf;     % overflow in an unstable run
        end
    end
end

fprintf('  Exact |y(T)| = %.2e\n\n', abs(y_exact(T)));
fprintf('  %-9s %-9s', 'h', 'h*|lam|');
fprintf('%-16s', names{:});
fprintf('\n  %s\n', repmat('-', 1, 105));

for i = 1:nh
    fprintf('  %-9g %-9.2f', h(i), h(i)*abs(lam));
    for k = 1:nm
        if Y_T(k,i) > 1
            fprintf('%-16s', 'unstable');
        else
            fprintf('%-16.2e', Y_T(k,i));
        end
    end
    fprintf('\n');
end

fprintf('\n');

% Figure 2: numerical solutions with a large and a moderate step

hp = [0.01 0.00125];
xx = linspace(0, T, 2000);
figure(2)

for j = 1:2
    x = 0:hp(j):T;
    subplot(1,2,j)
    plot(xx, real(y_exact(xx)), 'k', 'LineWidth', 2)
    hold on
    for k = 1:nm
        y = met{k}(x);
        plot(x, real(y), ['-' mk{k}], 'Color', col(k,:))
    end
    ylim([-1.5 1.5])
    grid on
    xlabel('x'); ylabel('Re(y)');
    title(sprintf('h = %g  (h|\\lambda| = %g)', hp(j), hp(j)*abs(lam)))
    if j == 1
        legend([{'Exact'}, names], 'Location', 'southwest')
    end
end

% Figure 3: |y_n| in log scale for the large step (growth or decay of each method)

x = 0:hp(1):T;
figure(3)
semilogy(xx, abs(y_exact(xx)), 'k', 'LineWidth', 2)
hold on

for k = 1:nm
    y = met{k}(x);
    semilogy(x, abs(y), ['-' mk{k}], 'Color', col(k,:), 'MarkerFaceColor', col(k,:))
end

ylim([1e-20 1e10])
grid on
legend([{'Exact'}, names], 'Location', 'southwest')
xlabel('x'); ylabel('|y_n|');
title(sprintf('Growth / decay of |y_n|, h = %g  (h|\\lambda| = %g)', hp(1), hp(1)*abs(lam)))