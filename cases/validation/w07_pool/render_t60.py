#!/usr/bin/env pvpython
"""Render T and velocity contours at t=60 for W-07 pool."""
import sys, os
sys.path.insert(0, '/usr/lib/python3/dist-packages')
from paraview.simple import *

CASE = os.path.dirname(os.path.abspath(__file__))
FOAM = os.path.join(CASE, 'w07_pool.foam')

# Load case
reader = OpenFOAMReader(registrationName='w07', FileName=FOAM)
reader.MeshRegions = ['/fluid/internalMesh', '/solid/internalMesh']
reader.CellArrays = ['T', 'U', 'C_Ca']
reader.UpdatePipeline()

animScene = GetAnimationScene()
animScene.UpdateAnimationUsingDataTimeSteps()
times = reader.TimestepValues
target = min(times, key=lambda t: abs(t - 60))
animScene.AnimationTime = target
reader.UpdatePipeline(target)
print(f"Rendering at t = {target}")

view = CreateRenderView()
view.ViewSize = [1600, 1000]
view.Background = [1, 1, 1]
view.CameraParallelProjection = 1
view.CameraViewUp = [0, 1, 0]

# === Figure 1: Near-wall T contour ===
display = Show(reader, view)
display.Representation = 'Surface'
ColorBy(display, ('CELLS', 'T'))
tLUT = GetColorTransferFunction('T')
tLUT.RescaleTransferFunction(293, 343)
tLUT.ApplyPreset('Blue to Red Rainbow', True)
display.SetScalarBarVisibility(view, True)
sbar = GetScalarBar(tLUT, view)
sbar.Title = 'T (K)'
sbar.ComponentTitle = ''
sbar.TitleColor = [0, 0, 0]
sbar.LabelColor = [0, 0, 0]

# Zoom: coupon + near-wall fluid (r=0..20mm, y=-4..30mm)
view.CameraPosition = [0.01, 0.013, 0.2]
view.CameraFocalPoint = [0.01, 0.013, 0.0]
view.CameraParallelScale = 0.02
Render()
SaveScreenshot(os.path.join(CASE, 'pv_T_nearwall_t60.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_T_nearwall_t60.png")

# === Figure 2: Full domain T ===
view.CameraPosition = [0.035, 0.165, 0.5]
view.CameraFocalPoint = [0.035, 0.165, 0.0]
view.CameraParallelScale = 0.18
Render()
SaveScreenshot(os.path.join(CASE, 'pv_T_full_t60.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_T_full_t60.png")

# === Figure 3: Velocity magnitude near wall ===
ColorBy(display, ('CELLS', 'U'))
uLUT = GetColorTransferFunction('U')
uLUT.RescaleTransferFunction(0, 0.01)
uLUT.ApplyPreset('Cool to Warm', True)
sbar2 = GetScalarBar(uLUT, view)
sbar2.Title = '|U| (m/s)'
sbar2.ComponentTitle = 'Magnitude'
sbar2.TitleColor = [0, 0, 0]
sbar2.LabelColor = [0, 0, 0]

# Near-wall zoom for velocity
view.CameraPosition = [0.01, 0.013, 0.2]
view.CameraFocalPoint = [0.01, 0.013, 0.0]
view.CameraParallelScale = 0.02
Render()
SaveScreenshot(os.path.join(CASE, 'pv_U_nearwall_t60.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_U_nearwall_t60.png")

# === Figure 4: Velocity full domain ===
view.CameraPosition = [0.035, 0.165, 0.5]
view.CameraFocalPoint = [0.035, 0.165, 0.0]
view.CameraParallelScale = 0.18
Render()
SaveScreenshot(os.path.join(CASE, 'pv_U_full_t60.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_U_full_t60.png")

print("\nDone. 4 contour figures rendered.")
