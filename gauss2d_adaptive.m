function I = gauss2d_adaptive(f, ax, bx, ay, by, tol, maxDepth)

% ============================================================
% TRUE ADAPTIVE 2D GAUSS–LEGENDRE QUADRATURE (4-point)
%
% Local adaptive integration using Gauss rule on quad-tree.
%
% Instead of uniform refinement, the algorithm:
%   - estimates error locally
%   - subdivides only regions with high error
%
% INPUT:
%   f        - function handle f(x,y)
%   ax,bx    - x interval
%   ay,by    - y interval
%   tol      - tolerance
%   maxDepth - recursion limit
%
% OUTPUT:
%   I        - approximate integral
% ============================================================

    if nargin < 7
        maxDepth = 10;
    end

    I = gauss_box(f, ax, bx, ay, by, tol, 0, maxDepth);

end


% ============================================================
% RECURSIVE QUAD-TREE GAUSS
% ============================================================

function I = gauss_box(f, ax, bx, ay, by, tol, depth, maxDepth)

    % coarse Gauss approximation
    I1 = gauss_local(f, ax, bx, ay, by);

    % split region
    mx = (ax + bx)/2;
    my = (ay + by)/2;

    I2 = gauss_local(f, ax, mx, ay, my) + ...
         gauss_local(f, mx, bx, ay, my) + ...
         gauss_local(f, ax, mx, my, by) + ...
         gauss_local(f, mx, bx, my, by);

    err = abs(I1 - I2);

    % stopping condition
    if err < tol || depth >= maxDepth
        I = I2;
        return;
    end

    % recursive refinement
    I = gauss_box(f, ax, mx, ay, my, tol/2, depth+1, maxDepth) + ...
        gauss_box(f, mx, bx, ay, my, tol/2, depth+1, maxDepth) + ...
        gauss_box(f, ax, mx, my, by, tol/2, depth+1, maxDepth) + ...
        gauss_box(f, mx, bx, my, by, tol/2, depth+1, maxDepth);

end


% ============================================================
% LOCAL 2D GAUSS (4-point tensor product)
% ============================================================

function I = gauss_local(f, ax, bx, ay, by)

    xi = [-0.8611363116, -0.3399810436, ...
           0.3399810436,  0.8611363116];

    wi = [0.3478548451, 0.6521451549, ...
          0.6521451549, 0.3478548451];

    hx = bx - ax;
    hy = by - ay;

    mx = (ax + bx)/2;
    my = (ay + by)/2;

    J = (hx/2)*(hy/2);

    I = 0;

    for p = 1:4
        for q = 1:4

            x = mx + (hx/2)*xi(p);
            y = my + (hy/2)*xi(q);

            I = I + wi(p)*wi(q)*f(x,y)*J;

        end
    end

end
