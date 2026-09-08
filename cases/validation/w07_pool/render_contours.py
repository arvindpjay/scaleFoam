#!/usr/bin/env pvpython
"""Render T and velocity contours for W-07 pool case using ParaView batch."""
import sys, os
sys.path.insert(0, '/usr/lib/python3/dist-packages')

from paraview.simple import *

CASE = os.path.dirname(os.path.abspath(__file__))
FOAM = os.path.join(CASE, 'w07_pool.foam')

# --- Load case ---
reader = OpenFOAMReader(registrationName='w07', FileName=FOAM)
reader.UpdatePipeline()

# Check available regions and arrays
print("Available regions:", reader.MeshRegions.Available)
print("Available times:", reader.TimestepValues)
print("Available cell arrays:", reader.CellArrays.Available)

# Select fluid + solid regions
reader.MeshRegions = ['/fluid/internalMesh', '/solid/internalMesh']
reader.CellArrays = ['T', 'U', 'C_Ca', 'p_rgh']
reader.UpdatePipeline()

# Set time to 25
animScene = GetAnimationScene()
animScene.UpdateAnimationUsingDataTimeSteps()
times = reader.TimestepValues
target = min(times, key=lambda t: abs(t - 25))
animScene.AnimationTime = target
reader.UpdatePipeline(target)
print(f"Rendering at t = {target}")

# --- View setup ---
view = CreateRenderView()
view.ViewSize = [1600, 1000]
view.Background = [1, 1, 1]

# ============================================================
# Figure 1: Temperature contour (near-wall zoom)
# ============================================================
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

# Near-wall zoom: r=0..20mm, y=-4..20mm
view.CameraPosition = [0.01, 0.008, 0.15]
view.CameraFocalPoint = [0.01, 0.008, 0.0]
view.CameraViewUp = [0, 1, 0]
view.CameraParallelScale = 0.015
view.CameraParallelProjection = 1

Render()
SaveScreenshot(os.path.join(CASE, 'pv_temperature_t25.png'), view,
               ImageResolution=[1600, 1000])
print("Saved: pv_temperature_t25.png")

# ============================================================
# Figure 2: Velocity magnitude
# ============================================================
ColorBy(display, ('CELLS', 'U'))
# Switch to magnitude
display.LookupTable = GetColorTransferFunction('U')
uLUT = GetColorTransferFunction('U')
uLUT.RescaleTransferFunction(0, 0.005)
uLUT.ApplyPreset('Cool to Warm', True)

sbar2 = GetScalarBar(uLUT, view)
sbar2.Title = '|U| (m/s)'
sbar2.ComponentTitle = 'Magnitude'
sbar2.TitleColor = [0, 0, 0]
sbar2.LabelColor = [0, 0, 0]

Render()
SaveScreenshot(os.path.join(CASE, 'pv_velocity_t25.png'), view,
               ImageResolution=[1600, 1000])
print("Saved: pv_velocity_t25.png")

# ============================================================
# Figure 3: Full domain temperature
# ============================================================
ColorBy(display, ('CELLS', 'T'))
tLUT.RescaleTransferFunction(293, 343)
display.SetScalarBarVisibility(view, True)

# Full domain view
view.CameraPosition = [0.035, 0.165, 0.5]
view.CameraFocalPoint = [0.035, 0.165, 0.0]
view.CameraParallelScale = 0.18

Render()
SaveScreenshot(os.path.join(CASE, 'pv_temperature_full_t25.png'), view,
               ImageResolution=[1600, 1000])
print("Saved: pv_temperature_full_t25.png")

print("\nDone. 3 figures rendered.")
