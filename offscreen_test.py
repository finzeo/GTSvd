import vtk
rw = vtk.vtkRenderWindow()
rw.SetOffScreenRendering(1)
rw.Render()
print("OK")
