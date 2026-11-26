import numpy as np
import matplotlib.pyplot as plt
import neutronics_material_maker as nmm

import openmc
from pathlib import Path
# Setting the cross section path to the correct location in the docker image.
# If you are running this outside the docker image you will have to change this path to your local cross section path.
openmc.config['cross_sections'] = '/home/boris/Data/endfb-viii.0-hdf5/cross_sections.xml'

# material found with: 
# all_materials = nmm.AvailableMaterials()
# print(all_materials.keys())


# Material object: Graphite stack 
graphite_mat = nmm.Material.from_library('Carbon, Graphite (reactor grade)').openmc_material
detector_mat = nmm.Material.from_library('Carbon, Graphite (reactor grade)').openmc_material # graphite as a place holder
air_gap = nmm.Material.from_library('Air (dry, near sea level)').openmc_material

mats = openmc.Materials([graphite_mat, detector_mat, air_gap])
mats.export_to_xml()

# inside-out hierarchy:Cell (rod, gap, block) → Universe (one brick) → RectLattice (the 8 × 12 grid) → Cell (front half-stack) → root_universe (the whole lab).
# geometry of unit brick

# define surfaces
p = 19.85 # lattice pitch
gap = 0.2 # air gap width

cyl_rod_surface = openmc.ZCylinder(r=p/10)
cyl_gap = openmc.ZCylinder(r=gap+(p/10))
brick_outer = openmc.model.RectangularPrism(width=p - gap, height=p - gap)

# regions
cyl_rod_cell = openmc.Cell(region=-cyl_rod_surface, fill = graphite_mat)
cyl_gap_cell = openmc.Cell(region= +cyl_rod_surface & -cyl_gap, fill = air_gap)
unit_brick_cell = openmc.Cell(region=+cyl_gap & -brick_outer, fill=graphite_mat)
brick_gap_cell = openmc.Cell(region=+brick_outer, fill=air_gap)

# universe
graphite_unit = openmc.Universe()
graphite_unit.add_cells([cyl_rod_cell, cyl_gap_cell, unit_brick_cell, brick_gap_cell])

# RectLattice: 8 bricks in x, 12 bricks in y -> universes shape is (ny, nx) = (12, 8)
nx, ny = 8, 12

simple_graphite_stack = openmc.RectLattice()
simple_graphite_stack.lower_left = (-nx*p/2, -ny*p/2)
simple_graphite_stack.pitch = (p, p)
simple_graphite_stack.universes = np.tile(graphite_unit, (ny, nx))

# Bounding cell for the stack -> root universe -> Geometry
stack_height = 238

stack_boundary = openmc.model.RectangularParallelepiped(
    xmin=-nx * p / 2, xmax=nx * p / 2,
    ymin=-ny * p / 2, ymax=ny * p / 2,
    zmin=-stack_height / 2, zmax=stack_height / 2,
    boundary_type='vacuum'
)

stack_cell = openmc.Cell(region=-stack_boundary, fill=simple_graphite_stack)
root_universe = openmc.Universe(cells=[stack_cell])

my_geometry = openmc.Geometry(root_universe)
my_geometry.export_to_xml()


# Quick 2D XY slice plot (much easier for inspecting thin air gaps)
xy_plot = openmc.SlicePlot()
xy_plot.basis = 'xy'
xy_plot.origin = (0.0, 0.0, 0.0)
xy_plot.width = (nx * p + 20.0, ny * p + 20.0)
xy_plot.pixels = (1000, 1500)
xy_plot.filename = 'plot_xy'
xy_plot.color_by = 'material'
xy_plot.colors = {graphite_mat: 'blue', air_gap: 'yellow', detector_mat: 'red'}

# 3D voxel plot sized closely to the stack
vox_plot = openmc.VoxelPlot()
vox_plot.origin = (0.0, 0.0, 0.0)
vox_plot.width = (nx * p + 20.0, ny * p + 20.0, stack_height + 20.0)
vox_plot.pixels = (100, 150, 50)
vox_plot.filename = 'plot_3d'
vox_plot.color_by = 'material'

plots = openmc.Plots([xy_plot, vox_plot])
plots.export_to_xml()

openmc.plot_geometry()
vox_plot.to_vtk(output='voxel_plot.vti')