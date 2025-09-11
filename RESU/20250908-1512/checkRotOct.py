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

# --- Posiciones de partículas ---
p1 = xdata[:, 0, :]
p2 = xdata[:, 1, :]
p3 = xdata[:, 2, :]
p4 = xdata[:, 3, :]

# --- Distancias ---
diag12 = np.linalg.norm(p1 - p2, axis=1)
diag34 = np.linalg.norm(p3 - p4, axis=1)
diff = np.abs(diag12 - diag34)

# --- Graficar ---
fig, axs = plt.subplots(3, 1, figsize=(10, 8), sharex=True)

axs[0].plot(time, diag12, label="Longitud diagonal 1–2", color='blue')
axs[0].set_ylabel("Distancia [m]")
axs[0].legend()
axs[0].grid(True)

axs[1].plot(time, diag34, label="Longitud diagonal 3–4", color='orange')
axs[1].set_ylabel("Distancia [m]")
axs[1].legend()
axs[1].grid(True)

axs[2].plot(time, diff, label="|1–2 − 3–4|", color='green')
axs[2].set_ylabel("Diferencia [m]")
axs[2].set_xlabel("Tiempo [s]")
axs[2].legend()
axs[2].grid(True)

# --- Mostrar números completos en eje Y ---
for ax in axs:
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{x:.3f}"))

plt.tight_layout()
plt.show()

