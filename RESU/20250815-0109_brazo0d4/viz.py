#!/usr/bin/env python3

import vtk, time, os, sys, h5py, json
from numpy import *
from mstorti.vtkutils import *
from mstorti.utils import *

frame1 = 0
frame2 = -1
mkvideo = 1
frame_inc = 2
interactive = False

phi0 = 145
phi0Rcam = -90
static_cam = 0
wcam = 0
wRcam = 0.0
Rcammax = 25
Rcammin = Rcammax
camelev = 10.0

# === Cargar data.json y xprtcl.h5 desde el directorio actual ===
rundir = '.'
with open(os.path.join(rundir, 'data.json')) as f:
    data = json.load(f)

ndim = 3
nprtcl = data["nprtcl"]
Dt = data["Dt"]
zcg = data["zcg"]
use_xpost = 'nxpost' in data
if use_xpost:
    nprtcl = data['nxpost']

icone = array(data["rigid_bodies"][0]["icone"]).reshape(-1, 2)

h5f = h5py.File(os.path.join(rundir, 'xprtcl.h5'), 'r')
xh = h5f['/xpost' if use_xpost else '/x'][:].reshape(-1, nprtcl*ndim)
nt = xh.shape[0]
nrb = data["nrb"]
xc = h5f['/xc'][:].reshape(-1, nrb*ndim)
qv = h5f['/q'][:].reshape(-1, 4)

# === Setup de VTK ===
ren = vtk.vtkRenderer()
renWin = vtk.vtkRenderWindow()
renWin.AddRenderer(ren)
renWin.SetSize(800, 600)
ren.SetBackground(.05, .1, .2)

lightKit = vtk.vtkLightKit()
lightKit.SetKeyLightIntensity(0.6)
lightKit.AddLightsToRenderer(ren)

rbar = 0.2
rprtcl = 0.2
rtail = 0.6 * rbar

box = box_t(x0=[0,-10,0], L=[20,20,20], color=[0,1,1], ren=ren, R=rbar)

# === Camara ===
cam = ren.GetActiveCamera()
xto = array([0,0,0])
xfrom = xto + 2.3*array([0.5,2,0.3])
cam.SetFocalPoint(xto)
cam.SetPosition(xfrom)
cam.SetViewUp(0.,0.,1.)

# === Particulas ===
spheres = [sphere2_t(10, color=[1,0,0], R=rprtcl) for _ in range(nprtcl)]
xnod = zeros((nprtcl, ndim))
for k in range(nprtcl):
    k1 = k*ndim
    spheres[k].xc = xh[0][k1:k1+ndim]
    xnod[k] = spheres[k].xc
    ren.AddActor(spheres[k].actor)

bars = tube_array_t(xnod, icone, ren, R=0.5*rbar)
for t in bars.tubes:
    t.actor.VisibilityOff()

qfloor = floor_t(N=20, L=20, ren=ren, z=-0.2)
qfloor.reset_coords([0,0])

# === Vehiculo STL ===
filename = os.path.abspath(os.path.join(rundir, "../../POST/bus.obj"))
reader = vtk.vtkOBJReader()
reader.SetFileName(filename)
reader.Update()

transform = vtk.vtkTransform()
transform.RotateX(90)
transform.RotateY(180)
transform.Translate(0, -zcg, 0)
transform.Scale(1.6, 1.6, 1.6)
m0 = vtk.vtkMatrix4x4()
m0.DeepCopy(transform.GetMatrix())

transformFilter = vtk.vtkTransformPolyDataFilter()
transformFilter.SetInputConnection(reader.GetOutputPort())
transformFilter.SetTransform(transform)
transformFilter.Update()

mapper = vtk.vtkPolyDataMapper()
mapper.SetInputConnection(transformFilter.GetOutputPort())

bus = vtk.vtkActor()
bus.SetMapper(mapper)
bus.GetProperty().SetOpacity(1.0)
bus.GetProperty().SetSpecular(0.6)
ren.AddActor(bus)

# === Trayectorias ===
use_tails = True
if use_tails:
    ntail = 80
    tails = [curved_tube_t(ren, npoints=ntail, color=[0,0,1], rtube=rtail)
             for _ in range(nprtcl)]

# === Inicializacion ===
renWin.Render()
w2i = vtk.vtkWindowToImageFilter()
w2i.SetInput(renWin)
w2i.Update()

writer = vtk.vtkPNGWriter()
writer.SetInputConnection(w2i.GetOutputPort())

if mkvideo:
    renWin.BordersOff()
    if os.path.isdir("./frames"):
        print("Ya existe ./frames, abortando.")
        sys.exit(1)
    os.mkdir("./frames")

frame = frame1
zframe = 0
while frame < nt and (frame2 < 0 or frame <= frame2):
    for k in range(nprtcl):
        k1 = k*ndim
        spheres[k].xc = xh[frame][k1:k1+ndim]
        spheres[k].reset_coords()
        bars.xnod[k] = spheres[k].xc
    bars.reset_coords()

    # === Transformar vehiculo ===
    m = vtk.vtkMatrix4x4()
    m.Identity()
    dx = xc[frame] - xc[0]
    dx[0] -= 6.1
    dx[2] += zcg
    for l in range(3):
        m.SetElement(l, 3, dx[l])

    # === Rotacion desde qv ===
    z = qv[frame]
    w, x, y, z_ = z[3], z[0], z[1], z[2]
    R = array([
        [1 - 2*(y**2 + z_**2), 2*(x*y - z_*w), 2*(x*z_ + y*w)],
        [2*(x*y + z_*w), 1 - 2*(x**2 + z_**2), 2*(y*z_ - x*w)],
        [2*(x*z_ - y*w), 2*(y*z_ + x*w), 1 - 2*(x**2 + y**2)]
    ])
    for j in range(3):
        for l in range(3):
            m.SetElement(j, l, R[j, l])
    m2 = vtk.vtkMatrix4x4()
    vtk.vtkMatrix4x4.Multiply4x4(m, m0, m2)
    transform.SetMatrix(m2)
    transformFilter.Update()

    if use_tails and frame >= 1:
        dftail = 5
        frame0 = max(0, frame - ntail * dftail)
        for kf in range(ntail):
            f = frame0 + float(kf) * (frame - frame0) / ntail
            f0 = int(floor(f))
            f1 = f0 + 1
            alpha = f - f0
            for kp in range(nprtcl):
                k1 = kp * ndim
                xp0 = xh[f0][k1:k1+ndim]
                xp1 = xh[f1][k1:k1+ndim]
                tails[kp].x[kf] = (1 - alpha) * xp0 + alpha * xp1
        for kp in range(nprtcl):
            tails[kp].reset_coords()

    # === Camara ===
    phi = phi0 * pi / 180.0 + wcam * frame
    Rcamav = (Rcammin + Rcammax) / 2.0
    DRcam = (Rcammax - Rcammin) / 2.0
    phiR = phi0Rcam * pi / 180.0 + wRcam * frame
    cer = camelev * pi / 180.0
    Rcam = (Rcamav + DRcam * sin(phiR))
    Hcam = sin(cer) * Rcam
    Rcam *= cos(cer)
    view_dir = array([Rcam*cos(phi), Rcam*sin(phi), Hcam])
    xto = xc[frame]
    cam.SetFocalPoint(xto)
    cam.SetPosition(xto + view_dir)
    qfloor.reset_coords(xc[frame])

    transformFilter.Update()
    renWin.Render()
    ren.ResetCameraClippingRange()

    # === Guardar imagen ===
    if mkvideo:
        w2i.Modified()
        png = './frames/frame.%04d.png' % zframe
        writer.SetFileName(png)
        writer.Write()
        zframe += 1
    else:
        time.sleep(0.05)

    frame += frame_inc

h5f.close()

