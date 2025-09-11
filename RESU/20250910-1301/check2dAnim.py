import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation

# --- Parámetros de visualización ---
speed_factor = 1.0  # >1 más lento, <1 más rápido
tail_length = 0     # cantidad de frames anteriores a mostrar (0 para desactivar)
# ------------------------------------

# --- Leer datos ---
with h5py.File("xprtcl.h5", "r") as f:
    x_flat = f["x"][:]

n_parts = 6
coords_per_part = 3
nt = x_flat.size // (n_parts * coords_per_part)
x_data = x_flat.reshape((nt, n_parts, coords_per_part))[:, :4, :]  # (Nt, 4, 3)

# --- Extraer proyecciones al plano XY ---
xy_data = x_data[:, :, :2]  # (Nt, 4, 2)

# --- Crear figura ---
fig, ax = plt.subplots(figsize=(6, 6))
points, = ax.plot([], [], 'ko')  # puntos
lines, = ax.plot([], [], 'b-')   # contorno del paralelogramo
diags, = ax.plot([], [], 'r--')  # diagonales

# Límites automáticos con margen
x_vals = xy_data[:, :, 0]
y_vals = xy_data[:, :, 1]
margin = 1.0
ax.set_xlim(x_vals.min() - margin, x_vals.max() + margin)
ax.set_ylim(y_vals.min() - margin, y_vals.max() + margin)
ax.set_aspect('equal')
ax.grid(True)
ax.set_title("Proyección 2D del paralelogramo")

def init():
    points.set_data([], [])
    lines.set_data([], [])
    diags.set_data([], [])
    return points, lines, diags

def update(frame):
    pts = xy_data[frame]

    # Orden para dibujar los bordes (cerrar el lazo)
    border_order = [0, 2, 1, 3, 0]  # según tu disposición

    # Bordes del paralelogramo
    lines.set_data(pts[border_order, 0], pts[border_order, 1])

    # Diagonales 1–2 y 3–4
    diag_x = [pts[0, 0], pts[1, 0], np.nan, pts[2, 0], pts[3, 0]]
    diag_y = [pts[0, 1], pts[1, 1], np.nan, pts[2, 1], pts[3, 1]]
    diags.set_data(diag_x, diag_y)

    # Partículas
    points.set_data(pts[:, 0], pts[:, 1])
    return points, lines, diags

# --- Crear animación ---
interval_ms = 30 * speed_factor
ani = animation.FuncAnimation(fig, update, frames=nt, init_func=init,
                              interval=interval_ms, blit=True, repeat=True)

plt.tight_layout()
plt.show()

