import sys
sys.path.insert(0, "/home/wj3939/iSALE/lib/")
import pySALEPlot as psp
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Arc

def add_half_ellipse(ax, center, a, b, angle_deg=0,
                     which='upper', edgecolor='k',
                     linewidth=2.5, linestyle='--', zorder=50):
    theta1, theta2 = (0, 180) if which == 'upper' else (180, 360)
    arc = Arc(center, width=2*a, height=2*b, angle=angle_deg,
              theta1=theta1, theta2=theta2,
              edgecolor=edgecolor, lw=linewidth,
              linestyle=linestyle, fill=False,
              zorder=zorder, clip_on=True)
    ax.add_patch(arc)

run_identifier = 'redo_sim_files'
file_identifier = 'falcon_9_layeredsim_nompor_case_1'
probe_lines = True
dirname = './Plots'
psp.mkdir_p(dirname)

model = psp.opendatfile('/home/wj3939/iSALE_jennyCentaur/share/' +
                        run_identifier + '/' + file_identifier + '/jdata.dat')
model.setScale('m')

steps = [0, 10, 25, 50, 150, 250]

step_0 = model.readStep(['Trx', 'Try'], 0)
y0 = np.asarray(step_0.data[1], dtype=float)
mass_tracer = np.asarray(model.tracerMass(), dtype=float)
has_mass = mass_tracer > 0.0

vmin_y0, vmax_y0 = np.nanmin(y0[has_mass]), np.nanmax(y0[has_mass])
vmin_P, vmax_P = 3, 10

# --- font sizes ---
FS_LABEL = 28   # axis labels, colorbar labels
FS_TICK  = 24   # tick labels (axes + colorbars)
FS_PANEL = 26   # panel (a)-(f) + time tags

plt.rcParams['font.size'] = FS_LABEL

fig, axes = plt.subplots(2, 3, figsize=(20, 12),
                         sharex=True, sharey=True,
                         constrained_layout=True)
axes = axes.ravel()
panel_labels = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']

for ax, i, lab in zip(axes, steps, panel_labels):
    step = model.readStep(['Pre', 'Trx', 'Try'], i)

    logP = np.log10(np.maximum(step.data[0], 1.0))

    pmP = ax.pcolormesh(model.x, model.y, logP,
                        vmin=vmin_P, vmax=vmax_P,
                        cmap='inferno', shading='auto')

    xt = np.asarray(step.data[1], dtype=float)
    yt = np.asarray(step.data[2], dtype=float)
    ok = np.isfinite(xt) & np.isfinite(yt) & has_mass
    scY = ax.scatter(-xt[ok], yt[ok], c=y0[ok],
                     vmin=-5, vmax=0,
                     cmap='jet', s=0.5, marker='.',
                     linewidths=0, rasterized=True)

    if probe_lines:
        add_half_ellipse(ax, center=(0.0, 0.0), a=5, b=1,
                         angle_deg=1, which='upper',
                         edgecolor='black', linewidth=1.5, linestyle='--')

    ax.axvline(0, color='white', lw=0.8)
    ax.set_xlim([-7.5, 7.5])
    ax.set_ylim([-5, 15])
    ax.set_aspect('equal')
    ax.tick_params(axis='both', labelsize=FS_TICK)

    ax.text(0.03, 0.96, '{} $t$ = {:.1f} ms'.format(lab, step.time * 1e3),
            transform=ax.transAxes, ha='left', va='top',
            fontsize=FS_PANEL, color='white',
            bbox=dict(facecolor='black', alpha=0.6, pad=3, edgecolor='none'))

for ax in axes[3:]:
    ax.set_xlabel('x [m]', fontsize=FS_LABEL)
for ax in axes[::3]:
    ax.set_ylabel('y [m]', fontsize=FS_LABEL)

cbL = fig.colorbar(scY, ax=axes, location='left', shrink=0.85, pad=0.02)
cbL.set_label(r'Initial Target Depth of Origin $y$ [m]', fontsize=FS_LABEL)
cbL.ax.tick_params(labelsize=FS_TICK)

cbR = fig.colorbar(pmP, ax=axes, location='right', shrink=0.85, pad=0.02)
cbR.set_label(r'$\log_{10}(P)$ [Pa]', fontsize=FS_LABEL)
cbR.ax.tick_params(labelsize=FS_TICK)

fig.savefig('{}/{}_y0_pressure_6panel.png'.format(dirname, file_identifier),
            dpi=300, bbox_inches='tight', pad_inches=0.05)
