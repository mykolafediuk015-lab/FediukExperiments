function I = trapez2d_adaptive(f, ax, bx, ay, by, tol, maxDepth)

% ============================================================
% TRUE ADAPTIVE 2D INTEGRATION (QUAD-TREE)
% USING COMPOSITE TRAPEZOIDAL RULE
%
% This is a LOCAL adaptive method:
% - splits domain recursively
% - refines only regions with large error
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

    I = adaptive_box(f, ax, bx, ay, by, tol, 0, maxDepth);

end


% ============================================================
% RECURSIVE FUNCTION
% ============================================================

function I = adaptive_box(f, ax, bx, ay, by, tol, depth, maxDepth)

    % trapezoidal approximation on current box

    I1 = trapez_box(f, ax, bx, ay, by);

    % split into 4 subboxes

    mx = (ax + bx)/2;
    my = (ay + by)/2;

    I2 = trapez_box(f, ax, mx, ay, my) + ...
         trapez_box(f, mx, bx, ay, my) + ...
         trapez_box(f, ax, mx, my, by) + ...
         trapez_box(f, mx, bx, my, by);

    err = abs(I1 - I2) / 3;

    % stopping conditions

    if err < tol || depth >= maxDepth
        I = I2;
        return;
    end

    % recursive refinement

    I = adaptive_box(f, ax, mx, ay, my, tol/2, depth+1, maxDepth) + ...
        adaptive_box(f, mx, bx, ay, my, tol/2, depth+1, maxDepth) + ...
        adaptive_box(f, ax, mx, my, by, tol/2, depth+1, maxDepth) + ...
        adaptive_box(f, mx, bx, my, by, tol/2, depth+1, maxDepth);

end


% ============================================================
% 2D TRAPEZOIDAL RULE ON ONE RECTANGLE
% ============================================================

function I = trapez_box(f, ax, bx, ay, by)

    fx1y1 = f(ax, ay);
    fx1y2 = f(ax, by);
    fx2y1 = f(bx, ay);
    fx2y2 = f(bx, by);

    I = (bx - ax)*(by - ay)/4 * ...
        (fx1y1 + fx1y2 + fx2y1 + fx2y2);

end
