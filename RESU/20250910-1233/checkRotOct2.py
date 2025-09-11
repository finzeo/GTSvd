import h5py
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

# --- Leer datos ---
with h5py.File("xprtcl.h5", "r") as f:
    xraw = f["x"][:]
    time = f["time"][:]

Nt = time.shape[0]
xdata = xraw.reshape(Nt, 6, 3)

# --- Posiciones ---
p1 = xdata[:, 0, :]
p2 = xdata[:, 1, :]
p3 = xdata[:, 2, :]
p4 = xdata[:, 3, :]

# --- Vectores diagonales ---
d12 = p2 - p1
d34 = p4 - p3

# --- Calcular ángulo entre vectores ---
dot = np.einsum('ij,ij->i', d12, d34)
norm12 = np.linalg.norm(d12, axis=1)
norm34 = np.linalg.norm(d34, axis=1)

cos_angle = dot / (norm12 * norm34)
cos_angle = np.clip(cos_angle, -1.0, 1.0)  # Evitar errores numéricos
angle_rad = np.arccos(cos_angle)
angle_deg = np.degrees(angle_rad)

# --- Imprimir rango para verificar ---
print("Ángulo mínimo [°]:", np.min(angle_deg))
print("Ángulo máximo [°]:", np.max(angle_deg))

# --- Graficar ---
plt.figure(figsize=(10, 4))
plt.plot(time, angle_deg, label="Ángulo entre diagonales", color="purple")
plt.ylabel("Ángulo [°]")
plt.xlabel("Tiempo [s]")
plt.grid(True)
plt.legend()

# Mostrar valores completos en eje Y
plt.gca().yaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{x:.2f}"))

plt.tight_layout()
plt.show()

