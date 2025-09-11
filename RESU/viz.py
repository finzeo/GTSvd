#! /usr/bin/env vtkpython

## In urubu and offscreen use this
#! /home/mstorti/SOFT/VTK/vtk-offscreen/bin/vtkpython
## Elsewhere use /usr/bin/env python

## Import some modules
import vtk, time, os, sys, signal, glob, re, h5py, json
import random as rndm
import subprocess
from numpy import *
import quaternion as quat
from math import pi,cos,sin,tan,atan
from mstorti.vtkutils import *
from mstorti.utils import *
print(quat)
#sys.exit(0)

renderer = vtk.vtkRenderer()
renderer.SetBackground(1, 1, 1)
render_window = vtk.vtkRenderWindow()
## render_window.SetOffScreenRendering(0)
# offscreen rendering
render_window.SetOffScreenRendering(1)
# render_window.AddRenderer(renderer)

frame1 = 0
frame2 = -1
nframes = -1
mkvideo = 1
frame_inc = 5
interactive = False

## Initial position of camera
phi0 = 155
## phi0 = 15
phi0Rcam = -90
## Do static or flying camera 
static_cam = 0

## Angular velocity of camera in rads/frame
wcam = 0
## wcam = pi/15000
wRcam = 0.0
# Distancia maxima a foco
Rcammax = 55
Rcammin = Rcammax
# Elevacion de la camara en grados (angulo azimutal)
## camelev = 5.0 
camelev = 20.0 
if False:
    ## Static elevated camera
    camelev = 80.0
    wcam = 0
    phi0 = 0
    
frame_forced = None
if mkvideo:
    pass
    ## frame2 = 1000
    ## frame_inc = 5

# Create the usual rendering stuff.
ren = vtk.vtkRenderer()
renWin = vtk.vtkRenderWindow()
renWin.SetOffScreenRendering(1)
renWin.AddRenderer(ren)
# renWin.SetSize(640,480)
renWin.SetSize(800,600)
# renWin.OffScreenRenderingOn();

ren.SetBackground(.05, .1, .2)

Lx = 1
Ly = Lx
Nx = 1
Ny = 1
Nz = 5

# Create a vtkLight, and set the light parameters.
if None:
    light = vtk.vtkLight()
    light.SetFocalPoint(xto)
    xl = array([L2+0.3*Lbox,0.8*Lbox,-Lbox])
    # xl = xfrom
    light.SetPosition(xl)
    ren.AddLight(light)

if True:
    lightKit = vtk.vtkLightKit()
    lightKit.SetKeyLightIntensity(0.6)
    lightKit.AddLightsToRenderer(ren)

## Run directory wherenthe H5 and JSON files are placed
# Colocar archivos .h5 y .json en el mismo directorio que este script para ejecutar lo siguiente
rundir = '.' 
## rundir = '/home/mstorti/PETSC/petscfem-cases-cpy/code-saturne/fsi/prtclex'
## Build a rocket visualization of the angular velocity vecor
omega = None
if 0:
    omega = arrow_t(color=[1,0,0],shaftr=0.1,tipl=0.5,tipr=0.2)
    ren.AddActor(omega.actor)
    omegah = h5f['omegah/value'][:]
    omegah = transpose(omegah)
    omega.v = array(omegah[0])

## Run directory wherenthe H5 and JSON files are placed
## cmd = 'resu.pl -r /home/mstorti/uruburesu/RESU -f'
## rundir = subprocess.check_output(cmd,shell=True)

# basedir = '/home/mstorti/PETSC/petscfem-cases/code-saturne/fsi/embedrot/RESU'
# cmd = 'resu.pl -r %s -f' % basedir

if False:
    resu = '../../freesurf/embedvof2/RESU/'
    cmd = 'resu.pl -r %s -f' % resu
    rundir = subprocess.check_output(cmd,shell=True).decode("utf-8")

rundir = './20250814-1126'
    
## Read JSON data from run
dj = rundir + '/data.json'
data = open(dj)
data = json.load(data)
ndim = 3
## nprtcl = data["nprtcl"]
nprtcl = 6
Dt = data["Dt"]
zcg = data["zcg"]

## Use the 'postprocessing' prtcls for the visualization
use_xpost = False
if 'nxpost' in data:
    nprtcl = data['nxpost']
    use_xpost = True

def conc2(ico1,ico2):
    if ico1 is None:
        ico1 = zeros([0,2],dtype=int)
    ico2 = array(ico2).reshape(-1,2)
    return concatenate((ico1,ico2))
    
## Bars connectivity
icone = None
if 'icone' in data:
    icone = conc2(icone,data['icone'])
for z in data['rigid_bodies']:
    icone = conc2(icone,z['icone'])

## Open the particle coords vector
h5f = h5py.File(rundir + '/xprtcl.h5','r')
xh = h5f['/x'][:]
if use_xpost:
    xh = h5f['/xpost'][:]
xh = xh.reshape(-1,nprtcl*ndim)
nt = xh.shape[0]
nrb  = data["nrb"]
xc = h5f['/xc'][:]
xc = xc.reshape(-1,nrb*ndim)
qv = h5f['/q'][:]
qv = qv.reshape(-1,4)

## Build a rocket visualization of the angular velocity vector
if False:
    omega = arrow_t(color=[1,0,0],shaftr=0.3,tipl=1.0,tipr=1.0)
    ren.AddActor(omega.actor)
    omegah = h5f['/omega'][:]
    omegah = omegah.reshape(-1,ndim)
    assert omegah.shape[0]==nt

## Modificacion de grosor de barras y particulas
## Radius of the bars
rbar = 0.3
## Radius of the prtcls
rprtcl = 0.3
## Radius of the tails
rtail = 0.2*rbar
## This is a reference box with bars
L = 20
box = box_t(x0=[0,-0.5*L,0],L=[L,L,L],
            color=[0,1,1],ren=ren,R=rbar) 
## x0 es un vertice de referencia, a partir del cual el vector
## L apunta hacia el vertice opuesto, definiendo box

## Set the focus and position of the camera
xto = array([0,0,0])
xfrom = xto+2.3*array([0.5,2,0.3])

## Set the camera params
cam = ren.GetActiveCamera()
cam.SetFocalPoint(xto)
cam.SetPosition(xfrom)
cam.SetViewUp(0.,0.,1.);

spheres = list(range(0,nprtcl))
xnod = zeros((nprtcl,ndim))
frame = 0
for k in range(0,nprtcl):
    spheres[k] = sphere2_t(10,color=[1,0,0],R=rprtcl)
    k1 = k*ndim
    spheres[k].xc = xh[frame][k1:k1+ndim]
    xnod[k] = xh[frame][k1:k1+ndim]
    ren.AddActor(spheres[k].actor)

print(xnod)
print(icone)
bars = tube_array_t(xnod,icone,ren,R=0.5*rbar)

## Hide the bars beacuse it is visualixed with the bus OBJ
# for t in bars.tubes:
#     t.actor.VisibilityOff()

## The floor of the 
qfloor = floor_t(N=20,L=20,ren=ren,z=-0.2)
## colors=[[1,0,0],[0,1,0]]
## qfloor = floor_t(20,20,z=-1)
qfloor.reset_coords([0,0])
              
filename = './bus.obj'
reader = vtk.vtkOBJReader()
reader.SetFileName(filename)
reader.Update()

transform = vtk.vtkTransform()
s = 40
transform.RotateX(90)
transform.RotateY(180)
## transform.Translate(6.1,0,0)
transform.Translate(0,-zcg,0)
s = 1.6
transform.Scale(s,s,s)
m0 =vtk.vtkMatrix4x4()
m0.DeepCopy(transform.GetMatrix())
transformFilter = vtk.vtkTransformPolyDataFilter()
transformFilter.SetInputConnection(reader.GetOutputPort())
transformFilter.SetTransform(transform)
transformFilter.Update()

mapper = vtk.vtkPolyDataMapper()
mapper.SetInputConnection(transformFilter.GetOutputPort())
    
bus = vtk.vtkActor()
bus.SetMapper(mapper)
# colors = vtk.vtkNamedColors()
# wcolor = colors.GetColor3d("gold")
bus.GetProperty().SetColor([0.70703,0.64844,0.25781]) ## Gold
bus.GetProperty().SetColor([0.6,0.6,0.6])
bus.GetProperty().SetOpacity(1.0)
bus.GetProperty().SetSpecular(0.6)
bus.VisibilityOff()

# Assign actor to the renderer
ren.AddActor(bus)

if interactive:
    iren = vtk.vtkRenderWindowInteractor()
    iren.SetRenderWindow(renWin)

    style = vtk.vtkInteractorStyleTrackballCamera()
    iren.SetInteractorStyle(style)
    iren.Initialize()
    iren.Start()
    sys.exit()

## Use tails for tracing the trajectory of each prtcl
use_tails = True
if use_tails:
    ## Number of
    ntail=80
    ## Create the tails
    tails = list(range(0,nprtcl))
    for k in range(0,nprtcl):
        ## c = [1,1,0] ## Yellow
        c = [0,0,1] ## Yellow
        tails[k] = curved_tube_t(ren,npoints=ntail,
                                 color=c,rtube=rtail)

# Render the scene
renWin.Render()

## This is used to store the frames
## for creating a movie
w2i = vtk.vtkWindowToImageFilter()
w2i.SetInput(renWin)
w2i.Update()

## The writer
writer = vtk.vtkPNGWriter()
writer.SetInputConnection(w2i.GetOutputPort())
# writer.SetCompressionToJPEG()

## This is added so that it gives time to set
## no border in the OpenGL window and other stuff
## like minimizing other windows. 
if mkvideo:
    renWin.Render()
    ## raw_input("Enter something to continue: ")
    renWin.BordersOff()
    if os.path.isdir("./frames"):
        if query_yes_no("./frames dir exist, delete? ","no"):
            os.system("/bin/rm -rf ./frames")
        else:
            print("ABORT!")
            sys.exit()
    os.mkdir("./frames")

# Loop while: rotating the camera and modify
# node coordinates
last = time.time()
frame = frame1
zframe = 0
while 1:
    now = time.time()
    if now>last+2:
        print("frame ",frame,time.asctime())
        last = now

    t = frame*Dt
    if frame>=nt:
        print('Exhausted frames. Exiting. nframes ',nt)
        break
    for k in range(0,nprtcl):
        k1 = k*ndim
        spheres[k].xc = xh[frame][k1:k1+ndim]
        spheres[k].reset_coords()
        bars.xnod[k] = spheres[k].xc
    bars.reset_coords()

    ## Transform the bus
    m =vtk.vtkMatrix4x4()
    m.Identity()
    dx = xc[frame]-xc[0]
    dx[0] -= 6.1
    dx[2] += zcg
    for l in range(0,3):
        m.SetElement(l,3,dx[l])
    
    ## q = quat.as_quat_array(qv[frame])
    z = qv[frame]
    q = quat.quaternion(z[3],z[0],z[1],z[2])
    mq = quat.as_rotation_matrix(q)
    for j in range(3):
        for l in range(3):
            m.SetElement(j,l,mq[j,l])
    m2 =vtk.vtkMatrix4x4()
    vtk.vtkMatrix4x4.Multiply4x4(m,m0,m2)
    transform.SetMatrix(m2)
    if 0 and frame>100:
        print(q)
        print(mq)
        print(m2)
        sys.exit(0)
    transformFilter.Update()

    ## Set the positions of the tails
    if use_tails and frame>=1:
        dftail = 5
        frame0 = frame-ntail*dftail
        if frame0<0:
            frame0 = 0
        for kf in range(0,ntail):
            f = frame0+float(kf)*(frame-frame0)/ntail
            f0 = int(floor(f))
            f1 = f0+1
            alpha = f-f0
            for kp in range(0,nprtcl):
                k1 = kp*ndim
                xp0 = xh[f0][k1:k1+ndim]
                xp1 = xh[f1][k1:k1+ndim]
                tails[kp].x[kf] = (1-alpha)*xp0+alpha*xp1
        for kp in range(0,nprtcl):
            tails[kp].reset_coords()
    
    ## Rocket
    if omega:
        omega.x = array([0,0,0])
        omega.v = 1.0*omegah[frame]
        omega.reset_coords()

    ## Update camera
    if True:
        phi = phi0*pi/180.0 + wcam*frame
        Rcamav =(Rcammin+Rcammax)/2.0
        DRcam = (Rcammax-Rcammin)/2.0
        phiR = phi0Rcam*pi/180.0 + wRcam*frame
        cer = camelev*pi/180.0
        Rcam = (Rcamav + DRcam*sin(phiR))
        Hcam = sin(cer)*Rcam
        Rcam *= cos(cer)
        view_dir = array([Rcam*cos(phi),Rcam*sin(phi),Hcam])
        ## Look at the center of the first vehicle
        ## xto = xc[frame][0:ndim]
        ## Look at the center of the assemble
        xto = xc[frame]
        xto = mean(xto.reshape(-1,ndim),0)
        cam.SetFocalPoint(xto)
        pfrom = xto + view_dir
        cam.SetPosition(pfrom)
        qfloor.reset_coords(xc[frame])
        
    transformFilter.Update()
    renWin.Render()
    ren.ResetCameraClippingRange()

    ## Save current frame
    if mkvideo:
        w2i.Modified()
        png = './frames/frame.%04d.png' % zframe
        writer.SetFileName(png)
        writer.Write()
        zframe += 1
    else:
        time.sleep(0.05)

    if (frame2>=0 and frame >= frame2) or (nframes>0 and zframe>nframes):
        break
    
    ## Update frame counter
    frame += frame_inc
    if frame_forced is not None:
        frame = frame_forced
        frame_forced = None
    
h5f.close()
