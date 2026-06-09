function I = trapez2d_auto(f, ax, bx, ay, by, tol)

% ============================================================
% COMPOSITE TRAPEZOIDAL RULE 2D
% USING NUMBER OF SUBINTERVALS (n, m)
% ============================================================

    % --------------------------------------------------------
    % number of subintervals (DISCRETIZATION PARAMETERS)
    % --------------------------------------------------------

    n = 4;   % x subintervals
    m = 4;   % y subintervals

    Iold = inf;
    maxIter = 9;

    fprintf("Starting trapezoidal 2D integration...\n");

    for iter = 1:maxIter

        % ----------------------------------------------------
        % nodes from subintervals
        % ----------------------------------------------------

        nx = n + 1;
        ny = m + 1;

        x = linspace(ax, bx, nx);
        y = linspace(ay, by, ny);

        hx = (bx - ax) / n;
        hy = (by - ay) / m;

        % ----------------------------------------------------
        % integration
        % ----------------------------------------------------

        I = 0;

        for i = 1:nx
            for j = 1:ny

                % trapezoidal weights (1D)
                if (i == 1 || i == nx)
                    wx = 0.5;
                else
                    wx = 1;
                end

                if (j == 1 || j == ny)
                    wy = 0.5;
                else
                    wy = 1;
                end

                val = f(x(i), y(j));

                if ~isfinite(val)
                    val = 0;
                end

                I = I + wx * wy * val;

            end
        end

        % correct scaling
        I = I * hx * hy;

        % ----------------------------------------------------
        % convergence check
        % ----------------------------------------------------

        err = abs(I - Iold);

        if err < tol
            fprintf("Converged after %d iterations\n", iter);
            fprintf("n = %d, m = %d\n", n, m);
            return;
        end

        Iold = I;

        % ----------------------------------------------------
        % refinement (subinterval doubling)
        % ----------------------------------------------------

        n = 2 * n;
        m = 2 * m;

        if n > 1024 || m > 1024
            warning("Grid too large");
            break;
        end

    end

    fprintf("WARNING: max iterations reached\n");
    fprintf("Final result = %.12f\n", I);

end
