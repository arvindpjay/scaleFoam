#!/usr/bin/env pvpython
"""Render T and velocity contours at t=300 for W-07 pool (end of Phase 1)."""
import sys, os
sys.path.insert(0, '/usr/lib/python3/dist-packages')
from paraview.simple import *

CASE = os.path.dirname(os.path.abspath(__file__))
FOAM = os.path.join(CASE, 'w07_pool.foam')

reader = OpenFOAMReader(registrationName='w07', FileName=FOAM)
reader.MeshRegions = ['/fluid/internalMesh', '/solid/internalMesh']
reader.CellArrays = ['T', 'U']
reader.UpdatePipeline()

animScene = GetAnimationScene()
animScene.UpdateAnimationUsingDataTimeSteps()
times = reader.TimestepValues
target = min(times, key=lambda t: abs(t - 300))
animScene.AnimationTime = target
reader.UpdatePipeline(target)
print(f"Rendering at t = {target}")

# --- Near-wall T ---
view = CreateRenderView()
view.ViewSize = [1600, 1000]
view.Background = [1, 1, 1]
view.CameraParallelProjection = 1
view.CameraViewUp = [0, 1, 0]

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

# Near-wall zoom
view.CameraPosition = [0.01, 0.013, 0.2]
view.CameraFocalPoint = [0.01, 0.013, 0.0]
view.CameraParallelScale = 0.02
Render()
SaveScreenshot(os.path.join(CASE, 'pv_T_nearwall_t300.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_T_nearwall_t300.png")

# Full domain T
view.CameraPosition = [0.035, 0.165, 0.5]
view.CameraFocalPoint = [0.035, 0.165, 0.0]
view.CameraParallelScale = 0.18
Render()
SaveScreenshot(os.path.join(CASE, 'pv_T_full_t300.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_T_full_t300.png")

# --- Near-wall velocity ---
ColorBy(display, ('CELLS', 'U'))
uLUT = GetColorTransferFunction('U')
uLUT.RescaleTransferFunction(0, 0.01)
uLUT.ApplyPreset('Cool to Warm', True)
sbar2 = GetScalarBar(uLUT, view)
sbar2.Title = '|U| (m/s)'
sbar2.ComponentTitle = 'Magnitude'
sbar2.TitleColor = [0, 0, 0]
sbar2.LabelColor = [0, 0, 0]

# Near-wall velocity
view.CameraPosition = [0.01, 0.013, 0.2]
view.CameraFocalPoint = [0.01, 0.013, 0.0]
view.CameraParallelScale = 0.02
Render()
SaveScreenshot(os.path.join(CASE, 'pv_U_nearwall_t300.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_U_nearwall_t300.png")

# Full domain velocity
view.CameraPosition = [0.035, 0.165, 0.5]
view.CameraFocalPoint = [0.035, 0.165, 0.0]
view.CameraParallelScale = 0.18
Render()
SaveScreenshot(os.path.join(CASE, 'pv_U_full_t300.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_U_full_t300.png")

# --- Streamlines (velocity vectors via glyphs) ---
# Extract fluid only for streamlines
fluidOnly = ExtractBlock(registrationName='fluidOnly', Input=reader)
fluidOnly.Selectors = ['/Root/fluid/internalMesh']
fluidOnly.UpdatePipeline(target)

# Glyph arrows
glyph = Glyph(registrationName='arrows', Input=fluidOnly, GlyphType='Arrow')
glyph.OrientationArray = ['CELLS', 'U']
glyph.ScaleArray = ['CELLS', 'U']
glyph.ScaleFactor = 5.0  # amplify for visibility
glyph.MaximumNumberOfSamplePoints = 3000
glyph.GlyphMode = 'Uniform Spatial Distribution'
glyph.UpdatePipeline(target)

# Near-wall view with arrows
view2 = CreateRenderView()
view2.ViewSize = [1600, 1000]
view2.Background = [1, 1, 1]
view2.CameraParallelProjection = 1
view2.CameraViewUp = [0, 1, 0]

# Show T field as background
disp_bg = Show(reader, view2)
disp_bg.Representation = 'Surface'
ColorBy(disp_bg, ('CELLS', 'T'))
tLUT2 = GetColorTransferFunction('T')
tLUT2.RescaleTransferFunction(293, 343)
disp_bg.Opacity = 0.6

# Show arrows
disp_arrows = Show(glyph, view2)
disp_arrows.Representation = 'Surface'
ColorBy(disp_arrows, ('POINTS', 'U'))
uLUT2 = GetColorTransferFunction('U')
uLUT2.RescaleTransferFunction(0, 0.01)
uLUT2.ApplyPreset('Cool to Warm', True)

view2.CameraPosition = [0.01, 0.025, 0.2]
view2.CameraFocalPoint = [0.01, 0.025, 0.0]
view2.CameraParallelScale = 0.035
Render()
SaveScreenshot(os.path.join(CASE, 'pv_vectors_t300.png'), view2, ImageResolution=[1600, 1000])
print("Saved: pv_vectors_t300.png")

print("\nDone. 5 figures rendered at t=300.")
