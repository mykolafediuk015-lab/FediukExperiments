function I = gauss2d_auto(f, ax, bx, ay, by, tol)

% ============================================================
% AUTOMATIC 2D GAUSS–LEGENDRE QUADRATURE (4-point)
%
% Composite Gauss quadrature with uniform mesh refinement
% and automatic stopping criterion.
%
% This is NOT adaptive in the local sense:
% it uses global h-refinement (nx, ny doubling).
%
% INPUT:
%   f   - function handle f(x,y)
%   ax  - x left bound
%   bx  - x right bound
%   ay  - y lower bound
%   by  - y upper bound
%   tol - stopping tolerance
%
% OUTPUT:
%   I   - approximate integral
% ============================================================

    % Gauss 4-point rule

    xi = [-0.8611363116, -0.3399810436, ...
           0.3399810436,  0.8611363116];

    wi = [0.3478548451, 0.6521451549, ...
          0.6521451549, 0.3478548451];

    % initial grid

    nx = 2;
    ny = 2;

    Iold = inf;

    maxIter = 10;

    for iter = 1:maxIter

        hx = (bx - ax)/nx;
        hy = (by - ay)/ny;

        I = 0;

        % loop over cells

        for i = 1:nx
            for j = 1:ny

                x0 = ax + (i-1)*hx;
                x1 = ax + i*hx;

                y0 = ay + (j-1)*hy;
                y1 = ay + j*hy;

                J = (hx/2)*(hy/2);

                for p = 1:4
                    for q = 1:4

                        x = (x1+x0)/2 + (hx/2)*xi(p);
                        y = (y1+y0)/2 + (hy/2)*xi(q);

                        I = I + wi(p)*wi(q)*f(x,y)*J;

                    end
                end

            end
        end

        err = abs(I - Iold);

        %fprintf("iter=%d nx=%d ny=%d I=%.12f err=%.3e\n", ...
        %        iter, nx, ny, I, err);

        if err < tol
            fprintf("Converged after %d iterations\n", iter);
            return;
        end

        Iold = I;

        nx = 2*nx;
        ny = 2*ny;

    end

    warning("Max iterations reached");

end
