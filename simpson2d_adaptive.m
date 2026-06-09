function I = simpson2d_adaptive(f, ax, bx, ay, by, tol, maxDepth)

% ============================================================
% TRUE ADAPTIVE 2D SIMPSON RULE (QUAD-TREE)
%
% Local adaptive integration using Simpson rule.
%
% Unlike global refinement methods, this algorithm:
%   - estimates error locally
%   - subdivides only where needed
%
% INPUT:
%   f        - function handle f(x,y)
%   ax,bx    - x interval
%   ay,by    - y interval
%   tol      - tolerance
%   maxDepth - recursion depth limit
%
% OUTPUT:
%   I        - approximate integral
% ============================================================

    if nargin < 7
        maxDepth = 10;
    end

    I = simpson_box(f, ax, bx, ay, by, tol, 0, maxDepth);

end


% ============================================================
% RECURSIVE ADAPTIVE ROUTINE
% ============================================================

function I = simpson_box(f, ax, bx, ay, by, tol, depth, maxDepth)

    % Simpson coarse approximation
    I1 = simpson_local(f, ax, bx, ay, by);

    % split region into 4 subrectangles
    mx = (ax + bx)/2;
    my = (ay + by)/2;

    I2 = simpson_local(f, ax, mx, ay, my) + ...
         simpson_local(f, mx, bx, ay, my) + ...
         simpson_local(f, ax, mx, my, by) + ...
         simpson_local(f, mx, bx, my, by);

    err = abs(I1 - I2);

    % stopping condition
    if err < tol || depth >= maxDepth
        I = I2;
        return;
    end

    % recursive refinement
    I = simpson_box(f, ax, mx, ay, my, tol/2, depth+1, maxDepth) + ...
        simpson_box(f, mx, bx, ay, my, tol/2, depth+1, maxDepth) + ...
        simpson_box(f, ax, mx, my, by, tol/2, depth+1, maxDepth) + ...
        simpson_box(f, mx, bx, my, by, tol/2, depth+1, maxDepth);

end


% ============================================================
% SIMPSON RULE ON ONE RECTANGLE (2D TENSOR PRODUCT)
% ============================================================

function I = simpson_local(f, ax, bx, ay, by)

    mx = (ax + bx)/2;
    my = (ay + by)/2;

    % 9 evaluation points (2D Simpson stencil)

    f11 = f(ax, ay);
    f12 = f(ax, my);
    f13 = f(ax, by);

    f21 = f(mx, ay);
    f22 = f(mx, my);
    f23 = f(mx, by);

    f31 = f(bx, ay);
    f32 = f(bx, my);
    f33 = f(bx, by);

    I = (bx-ax)*(by-ay)/36 * ...
        (f11 + f13 + f31 + f33 + ...
         4*(f12 + f21 + f23 + f32) + ...
         16*f22);

end
