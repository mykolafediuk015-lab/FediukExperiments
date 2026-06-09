function I = simpson2d_auto(f, ax, bx, ay, by, tol)

% ============================================================
% AUTOMATIC 2D INTEGRATION VIA COMPOSITE SIMPSON RULE
% USING NUMBER OF SUBINTERVALS (n, m)
%
% n, m MUST BE EVEN
% ============================================================

    % --------------------------------------------------------
    % number of subintervals (NOT nodes)
    % --------------------------------------------------------

    n = 4;   % x subintervals (must be even)
    m = 4;   % y subintervals (must be even)

    Iold = inf;
    maxIter = 9;

    fprintf("\nStarting Simpson 2D automatic integration...\n");

    for iter = 1:maxIter

        % ----------------------------------------------------
        % grid from subintervals
        % ----------------------------------------------------

        nx = n + 1;
        ny = m + 1;

        x = linspace(ax, bx, nx);
        y = linspace(ay, by, ny);

        hx = (bx - ax) / n;
        hy = (by - ay) / m;

        % ----------------------------------------------------
        % Simpson weights (1D)
        % ----------------------------------------------------

        wx = simpson_weights(nx);
        wy = simpson_weights(ny);

        % ----------------------------------------------------
        % integration
        % ----------------------------------------------------

        I = 0;

        for i = 1:nx
            for j = 1:ny

                val = f(x(i), y(j));

                if ~isfinite(val)
                    val = 0;
                end

                I = I + wx(i) * wy(j) * val;

            end
        end

        % ----------------------------------------------------
        % IMPORTANT: correct scaling
        % ----------------------------------------------------
        I = I * (hx * hy) / 9;

        % ----------------------------------------------------
        % error estimate
        % ----------------------------------------------------

        err = abs(I - Iold);

        if err < tol
            fprintf("Converged after %d iterations\n", iter);
            return;
        end

        Iold = I;

        % ----------------------------------------------------
        % refinement (keep EVEN n, m)
        % ----------------------------------------------------

        n = 2 * n;
        m = 2 * m;

        if n > 1024 || m > 1024
            warning("Grid too large");
            break;
        end

    end

end


% ============================================================
% 1D Simpson weights
% ============================================================

function w = simpson_weights(n)

    w = ones(1, n);

    for i = 2:n-1
        if mod(i-1, 2) == 1
            w(i) = 4;
        else
            w(i) = 2;
        end
    end

end
