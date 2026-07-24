"""
calculate_mass_impactor.py
This code calculates the mass of the impactor using the old method.
Author: William Jo
Date: April 29, 2025
Edit #1: Mark for deletion/obsolete folder, this is a slow method
since it uses lots of for loops to get the answer.
"""
import sys
sys.path.insert(0,"/home/wj3939/iSALE/lib")
import pySALEPlot as psp
import matplotlib.pyplot as plt
import numpy as np

dirname = './Data_Output'
psp.mkdir_p(dirname)

model = psp.opendatfile('/home/wj3939/iSALE_jennyCentaur/share/redo_sim_files/falcon_9_layeredsim_nompor_case_1/jdata.dat')
model.setScale('m')

# Get tracer masses (accounts for cylindrical geometry automatically)
mass_tracer = model.tracerMass()

# Read step 0 — position, density, material
step_0 = model.readStep(['Trx', 'Try', 'Trd', 'Trt'], 0)
x_pos_0   = step_0.data[0]
y_pos_0   = step_0.data[1]
den_pos_0 = step_0.data[2]
mat_pos_0 = step_0.data[3]

# --- Filter 1: above surface (impactor only) ---
above_surface = y_pos_0 > 0
x_imp   = x_pos_0[above_surface]
y_imp   = y_pos_0[above_surface]
den_imp = den_pos_0[above_surface]
mat_imp = mat_pos_0[above_surface]
mass_imp = mass_tracer[above_surface]

# --- Filter 2: non-zero density (exclude void/empty tracers) ---
nonzero = den_imp > 0
x_nz    = x_imp[nonzero]
y_nz    = y_imp[nonzero]
den_nz  = den_imp[nonzero]
mat_nz  = mat_imp[nonzero]
mass_nz = mass_imp[nonzero]

# --- Mass ---
total_mass = np.sum(mass_nz)
print(f"Total impactor mass: {total_mass:.2f} kg")
print(f"Total impactor mass: {total_mass/1000:.2f} tonnes")
print(f"Number of impactor tracers (non-void): {np.size(mass_nz)}")
for mat_id in np.unique(mat_nz):
        mat_mask = mat_nz == mat_id
        print(f"  Material {int(mat_id)}: {np.sum(mass_nz[mat_mask]):.2f} kg")

# --- Height ---
height = y_nz.max() - y_nz.min()
print(f"Impactor height: {height:.3f} m")
print(f"  y_min = {y_nz.min():.3f} m, y_max = {y_nz.max():.3f} m")

# --- Font size constants (change these to rescale everything) ---
FS_title    = 20
FS_label    = 18
FS_tick     = 16
FS_cbar_lbl = 18
FS_cbar_tick= 16

# --- Optional: plot tracer positions coloured by density ---
plt.figure(figsize=(10, 6))
sc = plt.scatter(x_nz, y_nz, c=den_nz, cmap='viridis', s=1)

cb = plt.colorbar(sc)
cb.set_label('Density ($kg/m^3$)', fontsize=FS_cbar_lbl)
cb.ax.tick_params(labelsize=FS_cbar_tick)

plt.xlabel('x (m)', fontsize=FS_label)
plt.ylabel('y (m)', fontsize=FS_label)
plt.xticks(fontsize=FS_tick)
plt.yticks(fontsize=FS_tick)
plt.gca().set_aspect('equal')
plt.title(f'Impactor tracers — total mass = {total_mass:.0f} kg', fontsize=FS_title)

plt.savefig(dirname + "/impactor_mass.png", dpi=500)
plt.close()
print("Plot saved.")

# --- Optional: mass by material ---