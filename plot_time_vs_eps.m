function plot_time_vs_eps()
    tol_values = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6];
    time_gauss_auto = zeros(size(tol_values));
    time_gauss_adapt = zeros(size(tol_values));

    f1 = @(x,y) exp(-200*((x-0.9).^2 + (y-0.9).^2));

    for i = 1:length(tol_values)
        tol = tol_values(i);

        tic; gauss2d_auto(f1, 0, 1, 0, 1, tol); time_gauss_auto(i) = toc;
        tic; gauss2d_adaptive(f1, 0, 1, 0, 1, tol); time_gauss_adapt(i) = toc;
    end

    figure;
    loglog(tol_values, time_gauss_auto, '-o', 'LineWidth', 2, 'DisplayName', 'Неадаптивний Гаусс');
    hold on;
    loglog(tol_values, time_gauss_adapt, '-s', 'LineWidth', 2, 'DisplayName', 'Адаптивний Гаусс');
    set(gca, 'XDir', 'reverse'); % Щоб точність зростала зліва направо
    xlabel('Задана точність \epsilon');
    ylabel('Час виконання (с)');
    title('Залежність часу обчислення від заданої точності (Приклад 1)');
    legend('Location', 'northwest');
    grid on;
    print('time_vs_eps.png', '-dpng', '-r300');
end
