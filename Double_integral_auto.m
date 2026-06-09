
format long;

disp("======================================================");
disp("АВТОМАТИЗОВАНЕ ТЕСТУВАННЯ МЕТОДІВ (ЧАС ТА ПОХИБКА)");
disp("======================================================");

% Точність
tol = 1e-4;

% ПРИКЛАД 1: ЛОКАЛЬНИЙ ПІК (RECTANGULAR DOMAIN)

disp(" ");
disp("==============================================");
disp("ПРИКЛАД 1: ЛОКАЛЬНИЙ ПІК (Таблиця 3.1)");
disp("==============================================");

f1 = @(x,y) exp(-200*((x-0.9).^2 + (y-0.9).^2));
I1_exact = (pi / (4 * 200)) * ( erf(sqrt(200)*(1 - 0.9)) - erf(sqrt(200)*(0 - 0.9)) )^2;

% Трапеції (Неадаптивний)
tic; I_apprx = trapez2d_auto(f1, 0, 1, 0, 1, tol); t = toc;
fprintf("Трапеції (неадапт): Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I1_exact), t);

% Трапеції (Адаптивний)
tic; I_apprx = trapez2d_adaptive(f1, 0, 1, 0, 1, tol); t = toc;
fprintf("Трапеції (адапт)  : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I1_exact), t);

% Сімпсон (Неадаптивний)
tic; I_apprx = simpson2d_auto(f1, 0, 1, 0, 1, tol); t = toc;
fprintf("Сімпсон (неадапт) : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I1_exact), t);

% Сімпсон (Адаптивний)
tic; I_apprx = simpson2d_adaptive(f1, 0, 1, 0, 1, tol); t = toc;
fprintf("Сімпсон (адапт)   : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I1_exact), t);

% Гаусс (Неадаптивний)
tic; I_apprx = gauss2d_auto(f1, 0, 1, 0, 1, tol); t = toc;
fprintf("Гаусс (неадапт)   : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I1_exact), t);

% Гаусс (Адаптивний)
tic; I_apprx = gauss2d_adaptive(f1, 0, 1, 0, 1, tol); t = toc;
fprintf("Гаусс (адапт)     : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I1_exact), t);


% ============================================================
% ПРИКЛАД 2: КРУГОВА ОБЛАСТЬ (UNIT DISK)
% ============================================================
disp(" ");
disp("==============================================");
disp("ПРИКЛАД 2: КРУГОВА ОБЛАСТЬ (Таблиця 3.2)");
disp("==============================================");

f2 = @(r,t) exp(-r.^2) .* r;
I2_exact = pi*(1-exp(-1));

% Трапеції (Неадаптивний)
tic; I_apprx = trapez2d_auto(f2, 0, 1, 0, 2*pi, tol); t = toc;
fprintf("Трапеції (неадапт): Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I2_exact), t);

% Трапеції (Адаптивний)
tic; I_apprx = trapez2d_adaptive(f2, 0, 1, 0, 2*pi, tol); t = toc;
fprintf("Трапеції (адапт)  : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I2_exact), t);

% Сімпсон (Неадаптивний)
tic; I_apprx = simpson2d_auto(f2, 0, 1, 0, 2*pi, tol); t = toc;
fprintf("Сімпсон (неадапт) : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I2_exact), t);

% Сімпсон (Адаптивний)
tic; I_apprx = simpson2d_adaptive(f2, 0, 1, 0, 2*pi, tol); t = toc;
fprintf("Сімпсон (адапт)   : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I2_exact), t);

% Гаусс (Неадаптивний)
tic; I_apprx = gauss2d_auto(f2, 0, 1, 0, 2*pi, tol); t = toc;
fprintf("Gauss (неадапт)   : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I2_exact), t);

% Гаусс (Адаптивний)
tic; I_apprx = gauss2d_adaptive(f2, 0, 1, 0, 2*pi, tol); t = toc;
fprintf("Гаусс (адапт)     : Похибка = %.2e | Час = %.4f с\n", abs(I_apprx - I2_exact), t);


% ============================================================
% ПРИКЛАД 3: МАЙЖЕ СИНГУЛЯРНІСТЬ З ОПТИМІЗОВАНОЮ МЕЖЕЮ
% ============================================================
disp(" ");
disp("==============================================");
disp("ПРИКЛАД 3: МОДИФІКОВАНИЙ ІНТЕГРАЛ (Таблиця 3.3)");
disp("==============================================");

f3 = @(r,t) ((1 - r.*cos(t)).*r) ./ (1 - 2*r.*cos(t) + r.^2);
I3_exact = 0.5;

bx_modified = 1 - 1e-4;

% Трапеції (Неадаптивний)
tic; I_apprx = trapez2d_auto(f3, 0, bx_modified, 0, 2*pi, tol); t = toc;
fprintf("Трапеції (неадапт): Похибка = %.2e | Час = %.4f с\n", abs((I_apprx / (2*pi)) - I3_exact), t);

% Трапеції (Адаптивний)
tic; I_apprx = trapez2d_adaptive(f3, 0, bx_modified, 0, 2*pi, tol); t = toc;
fprintf("Трапеції (адапт)  : Похибка = %.2e | Час = %.4f с\n", abs((I_apprx / (2*pi)) - I3_exact), t);

% Сімпсон (Неадаптивний)
tic; I_apprx = simpson2d_auto(f3, 0, bx_modified, 0, 2*pi, tol); t = toc;
fprintf("Сімпсон (неадапт) : Похибка = %.2e | Час = %.4f с\n", abs((I_apprx / (2*pi)) - I3_exact), t);

% Сімпсон (Адаптивний)
tic; I_apprx = simpson2d_adaptive(f3, 0, bx_modified, 0, 2*pi, tol); t = toc;
fprintf("Сімпсон (адапт)   : Похибка = %.2e | Час = %.4f с\n", abs((I_apprx / (2*pi)) - I3_exact), t);

% Гаусс (Неадаптивний)
tic; I_apprx = gauss2d_auto(f3, 0, bx_modified, 0, 2*pi, tol); t = toc;
fprintf("Гаусс (неадапт)   : Похибка = %.2e | Час = %.4f с\n", abs((I_apprx / (2*pi)) - I3_exact), t);

% Гаусс (Адаптивний)
tic; I_apprx = gauss2d_adaptive(f3, 0, bx_modified, 0, 2*pi, tol); t = toc;
fprintf("Гаусс (адапт)     : Похибка = %.2e | Час = %.4f с\n", abs((I_apprx / (2*pi)) - I3_exact), t);

disp(" ");
disp("Тестування завершено успішно!");
