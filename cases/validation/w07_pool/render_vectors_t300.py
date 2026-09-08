#!/usr/bin/env pvpython
"""Render velocity vectors and streamlines at t=300 for W-07 pool."""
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

# Extract fluid only
fluidOnly = ExtractBlock(registrationName='fluidOnly', Input=reader)
fluidOnly.Selectors = ['/Root/fluid/internalMesh']
fluidOnly.UpdatePipeline(target)

c2p = CellDatatoPointData(registrationName='c2p', Input=fluidOnly)
c2p.UpdatePipeline(target)

# ============================================================
# Figure 1: Near-wall glyph arrows (small, sparse)
# ============================================================
glyph = Glyph(registrationName='arrows', Input=c2p, GlyphType='Arrow')
glyph.OrientationArray = ['POINTS', 'U']
glyph.ScaleArray = ['POINTS', 'U']
glyph.ScaleFactor = 0.8
glyph.MaximumNumberOfSamplePoints = 800
glyph.UpdatePipeline(target)

view = CreateRenderView()
view.ViewSize = [1600, 1000]
view.Background = [1, 1, 1]
view.CameraParallelProjection = 1
view.CameraViewUp = [0, 1, 0]

# T background
disp_bg = Show(reader, view)
disp_bg.Representation = 'Surface'
ColorBy(disp_bg, ('CELLS', 'T'))
tLUT = GetColorTransferFunction('T')
tLUT.RescaleTransferFunction(293, 343)
tLUT.ApplyPreset('Blue to Red Rainbow', True)
disp_bg.SetScalarBarVisibility(view, True)
sbar = GetScalarBar(tLUT, view)
sbar.Title = 'T (K)'
sbar.ComponentTitle = ''
sbar.TitleColor = [0, 0, 0]
sbar.LabelColor = [0, 0, 0]

# Arrows colored black for contrast
disp_arr = Show(glyph, view)
disp_arr.Representation = 'Surface'
ColorBy(disp_arr, ('POINTS', ''))
disp_arr.AmbientColor = [0.0, 0.0, 0.0]
disp_arr.DiffuseColor = [0.0, 0.0, 0.0]

# Near-wall + plume
view.CameraPosition = [0.01, 0.04, 0.2]
view.CameraFocalPoint = [0.01, 0.04, 0.0]
view.CameraParallelScale = 0.05
Render()
SaveScreenshot(os.path.join(CASE, 'pv_vectors_nearwall_t300.png'), view, ImageResolution=[1600, 1000])
print("Saved: pv_vectors_nearwall_t300.png")

# ============================================================
# Figure 2: Full domain streamlines showing convection cell
# ============================================================
Delete(disp_arr)
Delete(glyph)

# Stream tracer from a vertical line seed
stream = StreamTracer(registrationName='streamlines', Input=c2p, SeedType='Line')
stream.SeedType.Point1 = [0.001, 0.001, 0.0]
stream.SeedType.Point2 = [0.001, 0.30, 0.0]
stream.SeedType.Resolution = 30
stream.MaximumStreamlineLength = 1.0
stream.IntegrationDirection = 'BOTH'
stream.UpdatePipeline(target)

# Tube for visibility
tube = Tube(registrationName='tubes', Input=stream)
tube.Radius = 0.0003
tube.NumberofSides = 8
tube.UpdatePipeline(target)

view2 = CreateRenderView()
view2.ViewSize = [1600, 1000]
view2.Background = [1, 1, 1]
view2.CameraParallelProjection = 1
view2.CameraViewUp = [0, 1, 0]

# T background
disp_bg2 = Show(reader, view2)
disp_bg2.Representation = 'Surface'
ColorBy(disp_bg2, ('CELLS', 'T'))
tLUT2 = GetColorTransferFunction('T')
tLUT2.RescaleTransferFunction(293, 343)
disp_bg2.Opacity = 0.6
disp_bg2.SetScalarBarVisibility(view2, True)

# Streamline tubes colored by velocity magnitude
disp_stream = Show(tube, view2)
disp_stream.Representation = 'Surface'
ColorBy(disp_stream, ('POINTS', 'U', 'Magnitude'))
uLUT = GetColorTransferFunction('U')
uLUT.RescaleTransferFunction(0, 0.01)
uLUT.ApplyPreset('Cool to Warm', True)
disp_stream.SetScalarBarVisibility(view2, True)
sbar2 = GetScalarBar(uLUT, view2)
sbar2.Title = '|U| (m/s)'
sbar2.ComponentTitle = ''
sbar2.TitleColor = [0, 0, 0]
sbar2.LabelColor = [0, 0, 0]

# Full convection cell view
view2.CameraPosition = [0.035, 0.15, 0.5]
view2.CameraFocalPoint = [0.035, 0.15, 0.0]
view2.CameraParallelScale = 0.17
Render()
SaveScreenshot(os.path.join(CASE, 'pv_streamlines_t300.png'), view2, ImageResolution=[1600, 1000])
print("Saved: pv_streamlines_t300.png")

# Near-wall streamlines
view2.CameraPosition = [0.01, 0.04, 0.2]
view2.CameraFocalPoint = [0.01, 0.04, 0.0]
view2.CameraParallelScale = 0.05
Render()
SaveScreenshot(os.path.join(CASE, 'pv_streamlines_nearwall_t300.png'), view2, ImageResolution=[1600, 1000])
print("Saved: pv_streamlines_nearwall_t300.png")

print("\nDone. 3 vector/streamline figures rendered.")
