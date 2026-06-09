import numpy as np
import matplotlib.pyplot as plt

# Створення сітки (500x500 точок для плавності графіка)
x = np.linspace(0, 1, 500)
y = np.linspace(0, 1, 500)
X, Y = np.meshgrid(x, y)

# Підінтегральна функція згідно з Прикладом 1
Z = np.exp(-200 * ((X - 0.9)**2 + (Y - 0.9)**2))

# Налаштування фігури та 3D-осей
fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection='3d')

# Побудова поверхні. colormap 'viridis' гарно підкреслює пік
surf = ax.plot_surface(X, Y, Z, cmap='viridis', edgecolor='none', alpha=0.9)

# Додавання кольорової шкали (опціонально)
fig.colorbar(surf, ax=ax, shrink=0.5, aspect=10, label='Значення f(x,y)')

# Налаштування підписів осей
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('f(x, y)')
ax.set_title('Підінтегральна функція $f(x,y) = e^{-200((x-0.9)^2 + (y-0.9)^2)}$', pad=20)

# Кут огляду (щоб пік було добре видно)
ax.view_init(elev=25, azim=-45)

# Збереження графіка у файл з високою роздільною здатністю
plt.savefig('example1_surface.png', dpi=300, bbox_inches='tight')

# Відображення графіка на екрані (для перевірки)
plt.show()