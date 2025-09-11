import h5py
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# ---------------------------
# LÍMITES MANUALES
# ---------------------------
xlim = (2.5, 6.0)
ylims = {
    "ulat": (-1, 0.5),
    "phi": (-3, 3),
    "phidot": (-2, 4),
    "psidot": (-2, 6),
}
# ---------------------------

# --- Cargar datos de prtclsys desde xprtcl.h5 ---
with h5py.File("xprtcl.h5", "r") as f:
    time = f["time"][:]
    ulat = f["ulat"][:]
    phi = f["phi"][:]*180/np.pi
    psi = f["psi"][:]*180/np.pi*(-1)

# --- Prevenir problemas en derivadas ---
# Asegurarse de que el tiempo esté estrictamente creciente
if not np.all(np.diff(time) > 0):
    raise ValueError("El vector de tiempo no es estrictamente creciente.")

# --- Derivadas numéricas seguras ---
def safe_derivative(var, time):
    dvar = np.diff(var)
    dt = np.diff(time)
    deriv = np.zeros_like(var)
    deriv[1:] = dvar / dt
    deriv[0] = deriv[1]  # replicar el primer valor
    return deriv

phidot = safe_derivative(phi, time)
psidot = safe_derivative(psi, time)
phiddot = safe_derivative(phidot, time)

# --- Cargar datos de Tunay ---
def load_tunay_csv(filename):
    df = pd.read_csv(filename)
    return df.iloc[:, 0].values, df.iloc[:, 1].values

time_t_ulat, ulat_t = load_tunay_csv("ulat_t.csv")
time_t_phi, phi_t = load_tunay_csv("phi_t.csv")
time_t_phidot, phidot_t = load_tunay_csv("phidot_t.csv")
time_t_psidot, psidot_t = load_tunay_csv("psidot_t.csv")

# --- Crear figura con subplots 2x2 ---
fig, axs = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
axs = axs.flatten()

# Datos para graficar
variables = [
    ("ulat", ulat, time, ulat_t, time_t_ulat, "ulat [m/s]"),
    ("phi", phi, time, phi_t, time_t_phi, "phi [°]"),
    ("phiddot", phiddot, time, 0*phidot_t, time_t_phidot, "phiddot [°/s]"),
    ("psidot", psidot, time, psidot_t, time_t_psidot, "psidot [°/s]"),
]

# Graficar cada subplot
for i, (key, val, t, val_t, t_t, ylabel) in enumerate(variables):
    axs[i].plot(t, val, label="prtclsys")
    axs[i].plot(t_t, val_t, '--', label="Tunay")
    axs[i].set_ylabel(ylabel)
    axs[i].grid(True)
    axs[i].legend()

    if xlim:
        axs[i].set_xlim(xlim)
    if ylims.get(key):
        axs[i].set_ylim(ylims[key])

axs[2].set_xlabel("time [s]")
axs[3].set_xlabel("time [s]")

plt.tight_layout()
plt.show()

