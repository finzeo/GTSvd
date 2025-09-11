#! /usr/bin/env python3

import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import trimesh

# === Función para convertir cuaternión [x, y, z, w] a matriz de rotación 3x3 ===
def quat_to_matrix(q):
    x, y, z, w = q
    return np.array([
        [1 - 2*y**2 - 2*z**2,     2*x*y - 2*z*w,     2*x*z + 2*y*w],
        [2*x*y + 2*z*w,     1 - 2*x**2 - 2*z**2,     2*y*z - 2*x*w],
        [2*x*z - 2*y*w,         2*y*z + 2*x*w, 1 - 2*x**2 - 2*y**2]
    ])

# === Cargar datos ===
with h5py.File("xprtcl.h5", "r") as f:
    x_flat = f["x"][:]
    q_flat = f["q"][:]  # vector 1D de largo 4*Nt

n_parts = 6
coords_per_part = 3
nt = x_flat.size // (n_parts * coords_per_part)
x_data = x_flat.reshape((nt, n_parts, coords_per_part))
q_data = q_flat.reshape((nt, 4))  # <<< ESTA ES LA CORRECCIÓN CLAVE

# === Cargar modelo STL ===
mesh = trimesh.load('../../POST/bus.stl', force='mesh')
mesh_vertices = np.array(mesh.vertices)
mesh_faces = np.array(mesh.faces)

# Centrar el modelo en su propio centroide
mesh_center = mesh_vertices.mean(axis=0)
mesh_vertices -= mesh_center

# === Crear figura ===
fig = plt.figure(figsize=(8, 6))
ax = fig.add_subplot(111, projection='3d')
ax.set_box_aspect([1, 1, 1])

# Dibujar malla z=0
grid_size = 10
grid_range = np.linspace(-grid_size, grid_size, 21)
for y in grid_range:
    ax.plot(grid_range, [y]*len(grid_range), [0]*len(grid_range), color='gray', lw=0.3, alpha=0.5)
for x in grid_range:
    ax.plot([x]*len(grid_range), grid_range, [0]*len(grid_range), color='gray', lw=0.3, alpha=0.5)

# Ejes
ax.quiver(0, 0, 0, 1, 0, 0, length=3, color='r')
ax.quiver(0, 0, 0, 0, 1, 0, length=3, color='g')
ax.quiver(0, 0, 0, 0, 0, 1, length=3, color='b')
ax.text(3.2, 0, 0, 'X', color='r')
ax.text(0, 3.2, 0, 'Y', color='g')
ax.text(0, 0, 3.2, 'Z', color='b')

# Límite fijo para y y z
all_coords = x_data.reshape(-1, 3)
ymin, ymax = all_coords[:, 1].min(), all_coords[:, 1].max()
zmin, zmax = all_coords[:, 2].min(), all_coords[:, 2].max()
ax.set_ylim(ymin - 1, ymax + 1)
ax.set_zlim(zmin - 1, zmax + 1)

# Elementos animados
points, = ax.plot([], [], [], 'o', color='black', markersize=6)
bus_poly = Poly3DCollection([], color='gray', alpha=0.6)
ax.add_collection3d(bus_poly)

# Init
def init():
    ax.set_xlim(all_coords[:, 0].min() - 1, all_coords[:, 0].max() + 1)
    return points, bus_poly

# Update
def update(frame):
    coords = x_data[frame]
    x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
    points.set_data(x, y)
    points.set_3d_properties(z)

    center = coords.mean(axis=0)
    R = quat_to_matrix(q_data[frame])
    transformed_vertices = (R @ mesh_vertices.T).T + center
    poly3d = [transformed_vertices[face] for face in mesh_faces]
    bus_poly.set_verts(poly3d)

    ax.set_xlim(center[0] - 10, center[0] + 10)  # solo x se actualiza
    return points, bus_poly

# Crear animación
ani = animation.FuncAnimation(
    fig, update, frames=nt, init_func=init, interval=30,
    blit=False, repeat=True
)

plt.tight_layout()
plt.show()

