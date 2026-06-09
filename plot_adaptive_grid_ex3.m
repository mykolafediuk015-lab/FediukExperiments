function plot_adaptive_grid_ex3()
    % Налаштування фігури
    figure('Name', 'Adaptive Mesh for Example 3', 'Position', [100, 100, 800, 600]);
    hold on;

    % Підінтегральна функція з Прикладу 3
    f3 = @(r,t) ((1 - r.*cos(t)).*r) ./ (1 - 2*r.*cos(t) + r.^2);

    tol = 1e-4;
    maxDepth = 7; % Обмеження глибини для кращої читабельності графіка

    draw_box(f3, 0, 1, 0, 2*pi, tol, 0, maxDepth);

    % Оформлення осей
    axis([0 1 0 2*pi]);
    xlabel('Радіус r');
    ylabel('Кут \phi');
    hold off;

    % Збереження графіка у високій якості
    print('example3_mesh.png', '-dpng', '-r300');
end

function I = draw_box(f, ax, bx, ay, by, tol, depth, maxDepth)
    I1 = gauss_local(f, ax, bx, ay, by);

    mx = (ax + bx)/2;
    my = (ay + by)/2;

    I2 = gauss_local(f, ax, mx, ay, my) + ...
         gauss_local(f, mx, bx, ay, my) + ...
         gauss_local(f, ax, mx, my, by) + ...
         gauss_local(f, mx, bx, my, by);

    err = abs(I1 - I2);

    if err < tol || depth >= maxDepth
        rectangle('Position', [ax, ay, bx-ax, by-ay], 'EdgeColor', 'k');
        I = I2;
        return;
    end

    I = draw_box(f, ax, mx, ay, my, tol/2, depth+1, maxDepth) + ...
        draw_box(f, mx, bx, ay, my, tol/2, depth+1, maxDepth) + ...
        draw_box(f, ax, mx, my, by, tol/2, depth+1, maxDepth) + ...
        draw_box(f, mx, bx, my, by, tol/2, depth+1, maxDepth);
end

function I = gauss_local(f, ax, bx, ay, by)
    xi = [-0.8611363116, -0.3399810436, 0.3399810436, 0.8611363116];
    wi = [0.3478548451, 0.6521451549, 0.6521451549, 0.3478548451];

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
