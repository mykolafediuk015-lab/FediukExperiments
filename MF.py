import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

fig, ax = plt.subplots(figsize=(7, 7))

# Peak location
peak_x = 0.9
peak_y = 0.9

# -------------------------------------------------
# Recursive adaptive refinement
# -------------------------------------------------

def refine(ax, x, y, size, depth, max_depth):

    # Current cell bounds
    x1 = x
    x2 = x + size

    y1 = y
    y2 = y + size

    # Refinement region around peak
    region_size = 0.25 / (depth + 1)

    intersects_peak_region = (
        x2 >= peak_x - region_size and
        x1 <= peak_x + region_size and
        y2 >= peak_y - region_size and
        y1 <= peak_y + region_size
    )

    if depth < max_depth and intersects_peak_region:

        half = size / 2

        refine(ax, x, y, half, depth + 1, max_depth)
        refine(ax, x + half, y, half, depth + 1, max_depth)
        refine(ax, x, y + half, half, depth + 1, max_depth)
        refine(ax, x + half, y + half, half, depth + 1, max_depth)

    else:

        rect = Rectangle(
            (x, y),
            size,
            size,
            fill=False,
            linewidth=0.7
        )

        ax.add_patch(rect)

# -------------------------------------------------
# Generate mesh
# -------------------------------------------------

refine(ax, 0, 0, 1, depth=0, max_depth=7)

# -------------------------------------------------
# Peak marker
# -------------------------------------------------

ax.plot(peak_x, peak_y, 'ko', markersize=4)
ax.text(0.905, 0.905, 'Peak', fontsize=10)

# -------------------------------------------------
# Formatting
# -------------------------------------------------

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)

ax.set_aspect('equal')

ax.set_xlabel(r'$x$')
ax.set_ylabel(r'$y$')

ax.set_title('Adaptive mesh refinement for Example 1')

plt.tight_layout()

plt.savefig(
    'adaptive_mesh.png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()