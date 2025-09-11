import h5py
import numpy as np

with h5py.File("xprtcl.h5", "r") as f:
    xraw = f["x"][:]
    time = f["time"][:]

Nt = time.shape[0]
xdata = xraw.reshape(Nt, 6, 3)

# Ver primer paso de tiempo
print("Paso de tiempo 0:")
for i in range(6):
    print(f"P{i+1} =", xdata[0, i])
