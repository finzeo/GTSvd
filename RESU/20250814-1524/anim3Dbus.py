import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
import trimesh

# === Parámetros modificables ===
speed_factor = 1.0
zoom = 20
elev = 20
azim = 135
# ==============================

# --- Cargar datos de xprtcl.h5 ---
with h5py.File("xprtcl.h5", "r") as f:
    x_flat = f["x"][:]

n_parts = 6
coords_per_part = 3
nt = x_flat.size // (n_parts * coords_per_part)
x_data = x_flat.reshape((nt, n_parts, coords_per_part))  # (Nt, 6, 3)

# --- Reducir cantidad de frames ---
skip = 3
x_data = x_data[::skip]
nt = x_data.shape[0]

# --- Crear figura 3D ---
fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111, projection='3d')
ax.set_box_aspect([1, 1, 1])

# --- Límites del gráfico ---
all_coords = x_data.reshape(-1, 3)
xmin, xmax = all_coords[:, 0].min(), all_coords[:, 0].max()
ymin, ymax = all_coords[:, 1].min(), all_coords[:, 1].max()
zmin, zmax = all_coords[:, 2].min(), all_coords[:, 2].max()

# --- Dibujar malla en z=0 ---
grid_size = 10
grid_range = np.linspace(-grid_size, grid_size, 21)
for y in grid_range:
    ax.plot(grid_range, [y]*len(grid_range), [0]*len(grid_range), color='gray', lw=0.3, alpha=0.5)
for x in grid_range:
    ax.plot([x]*len(grid_range), grid_range, [0]*len(grid_range), color='gray', lw=0.3, alpha=0.5)

# --- Dibujar ejes coordenados ---
ax.quiver(0, 0, 0, 1, 0, 0, length=3, color='r', arrow_length_ratio=0.1)
ax.quiver(0, 0, 0, 0, 1, 0, length=3, color='g', arrow_length_ratio=0.1)
ax.quiver(0, 0, 0, 0, 0, 1, length=3, color='b', arrow_length_ratio=0.1)
ax.text(3.2, 0, 0, 'X', color='r')
ax.text(0, 3.2, 0, 'Y', color='g')
ax.text(0, 0, 3.2, 'Z', color='b')

# --- Elementos animados ---
points, = ax.plot([], [], [], 'o', color='black', markersize=6)
lines = Line3DCollection([], colors='blue', linewidths=1.5)
ax.add_collection3d(lines)

# --- Conectividad del octaedro (edges) ---
edges = [(0, 1), (0, 2), (0, 3), (0, 4),
         (1, 2), (2, 3), (3, 4), (4, 1),
         (5, 1), (5, 2), (5, 3), (5, 4)]

# --- Cargar y preparar el modelo bus.obj ---
#mesh = trimesh.load('../../POST/bus.obj', force='mesh')
mesh = trimesh.load('../../POST/bus.stl', force='mesh')
bus_vertices = mesh.vertices - mesh.center_mass  # Centrado
bus_faces = mesh.faces
bus_poly = Poly3DCollection(bus_vertices[bus_faces], color=(0.6, 0.6, 0.6), alpha=0.6)
ax.add_collection3d(bus_poly)

# --- Inicializar animación ---
def init():
    ax.set_xlim(xmin - 1, xmax + 1)
    ax.set_ylim(ymin - 1, ymax + 1)
    ax.set_zlim(zmin - 1, zmax + 1)
    ax.view_init(elev=elev, azim=azim)
    ax.dist = zoom

    # === Forzar aspecto cúbico ===
    max_range = np.array([xmax - xmin, ymax - ymin, zmax - zmin]).max() / 2.0
    mid_x = (xmax + xmin) * 0.5
    mid_y = (ymax + ymin) * 0.5
    mid_z = (zmax + zmin) * 0.5
    ax.set_xlim(mid_x - max_range, mid_x + max_range)
    ax.set_ylim(mid_y - max_range, mid_y + max_range)
    ax.set_zlim(mid_z - max_range, mid_z + max_range)
    
    return points, lines, bus_poly

# --- Actualizar cada frame ---
def update(frame):
    coords = x_data[frame]
    x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
    points.set_data(x, y)
    points.set_3d_properties(z)

    # Dibujar líneas del octaedro
    segments = [(coords[i], coords[j]) for i, j in edges]
    lines.set_segments(segments)

    # Mover el bus al centro de masa
    com = coords.mean(axis=0)
    bus_poly.set_verts([bus_vertices[face] + com for face in bus_faces])

  # --- Aquí: actualizar solo X dinámicamente ---
    ax.set_xlim(com[0] - 10, com[0] + 10)  # solo X se mueve
    ax.set_ylim(-8, 4)                     # Y fijo
    ax.set_zlim(-0.4, 5)                     # Z fijo
    return points, lines, bus_poly

# --- Crear animación ---
interval_ms = 30 * speed_factor
ani = animation.FuncAnimation(
    fig, update, frames=nt, init_func=init,
    interval=interval_ms, blit=False, repeat=True
)

plt.tight_layout()
plt.show()

