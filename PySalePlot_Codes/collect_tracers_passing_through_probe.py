# -*- coding: utf-8 -*-
import sys
import os
from multiprocessing import Pool

sys.path.insert(0, "/home/wj3939/iSALE/lib/")
import pySALEPlot as psp
import numpy as np

# --------------------------------
# GLOBAL CONFIG
# --------------------------------
run_identifier           = 'falcon_9_impacts'
file_identifier_pattern  = 'falcon_9_layeredsim_nompor_case_{}'

PLOT_DIR       = './Plots'
DATA_DIR       = './Data_Output'
DATA_INPUT_DIR = './Data_Input'

os.makedirs(PLOT_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

# Ejection angle threshold (degrees from horizontal)
# > SPIKE_ANGLE_DEG  -> spike   (near-vertical)
# <= SPIKE_ANGLE_DEG -> curtain (shallow)
SPIKE_ANGLE_DEG = 60.0


# --------------------------------
# HELPERS
# --------------------------------
def ejection_angle_deg(dxdt, dydt):
    """Angle from horizontal in [0, 90] degrees."""
    return np.degrees(np.arctan2(np.abs(dydt), np.abs(dxdt)))


def save_csv(path, data, header):
    np.savetxt(path, data, header=header, delimiter=",")


# --------------------------------
# PER-CASE WORKER
# --------------------------------
def process_case(case_num: int):
    """
    Process ONE case (all timesteps).
    Writes four CSV files per timestep:
        target_spike, target_curtain,
        impactor_spike, impactor_curtain
    Each CSV includes angle_deg as an extra column.
    """
    file_identifier = file_identifier_pattern.format(case_num)
    print(f"\n=== Starting case {case_num}: {file_identifier} ===")

    # --- open data ---
    jdata_path = (f'/home/wj3939/iSALE_raptor/share/'
                  f'{run_identifier}/{file_identifier}/jdata.dat')
    model = psp.opendatfile(jdata_path)
    model.setScale('m')

    mass_tracer = np.asarray(model.tracerMass(), dtype=float)

    # --- initial split (fixed at step 0) ---
    step_0 = model.readStep(['Trx', 'Try', 'Trd', 'Trt'], 0)
    x0     = np.asarray(step_0.data[0], dtype=float)
    y0     = np.asarray(step_0.data[1], dtype=float)

    target_idx   = np.where(y0 <= 0.0)[0]
    impactor_idx = np.where(y0 >  0.0)[0]

    print(f"[case {case_num}] target:   {target_idx.size}")
    print(f"[case {case_num}] impactor: {impactor_idx.size}")

    counted_flag_target   = np.zeros(target_idx.size,   dtype=bool)
    counted_flag_impactor = np.zeros(impactor_idx.size, dtype=bool)
    seen_tgt_ids = set()

    # --- load ice layer file ---
    ice_layer_file = os.path.join(DATA_INPUT_DIR,
                                  f"{run_identifier}_ice_layer.csv")
    layers = np.genfromtxt(ice_layer_file, delimiter=",", names=True)
    z_top  = layers["z_top"]
    z_bot  = layers["z_bot"]
    w_ice  = layers["ice_wt"]

    # --- time loop ---
    start_step = 1
    end_step   = 251

    for i in range(start_step, end_step):

        if i % 25 == 0:
            print(f"[case {case_num}] timestep {i}")

        step_im1 = model.readStep(['Trx', 'Try', 'Trd', 'Trt'], i-1)
        step_i   = model.readStep(['Trx', 'Try', 'Trd', 'Trt'], i)
        step_ip1 = model.readStep(['Trx', 'Try', 'Trd', 'Trt'], i+1)

        dt = 0.5 * ((step_i.time - step_im1.time) + (step_ip1.time - step_i.time))

        x_im1 = np.asarray(step_im1.data[0], dtype=float)
        x_i   = np.asarray(step_i.data[0],   dtype=float)
        x_ip1 = np.asarray(step_ip1.data[0], dtype=float)
        y_im1 = np.asarray(step_im1.data[1], dtype=float)
        y_i   = np.asarray(step_i.data[1],   dtype=float)
        y_ip1 = np.asarray(step_ip1.data[1], dtype=float)

        dxdt      = (x_ip1 - x_im1) / (2.0 * dt)
        dydt      = (y_ip1 - y_im1) / (2.0 * dt)
        speed     = np.hypot(dxdt, dydt)
        angle_deg = ejection_angle_deg(dxdt, dydt)

        # ========================
        # TARGET
        # ========================
        x_t   = x_i[target_idx];       y_t   = y_i[target_idx]
        dx_t  = dxdt[target_idx];      dy_t  = dydt[target_idx]
        sp_t  = speed[target_idx];     m_t   = mass_tracer[target_idx]
        ang_t = angle_deg[target_idx]

        finite_t    = np.isfinite(x_t) & np.isfinite(y_t) & np.isfinite(dy_t)
        mask_full_t = (
            (y_t > 0.1) &
            (((x_t / /5.0)**2 + (y_t / 1.0)**2) > 1.0) &
            ((x_t**2 + y_t**2) < 10.0**2) &
            finite_t
        )
        mask_new_t = mask_full_t & (~counted_flag_target)

        # global tracer IDs for new hits
        rows_tgt    = target_idx[mask_new_t]
        y0_probe    = y0[rows_tgt]
        depth_probe = -y0_probe   # positive depth (m)

        # assign to ice layer
        layer_idx = np.full(depth_probe.size, -1, dtype=int)
        for k in range(len(w_ice)):
            in_layer = (depth_probe >= z_top[k]) & (depth_probe < z_bot[k])
            layer_idx[in_layer] = k
        if np.any(layer_idx < 0):
            raise RuntimeError(
                f"[case {case_num}] step {i}: some target tracers "
                f"not assigned to any ice layer"
            )

        # duplicate ID guard
        dup_ids_t = [rid for rid in rows_tgt if rid in seen_tgt_ids]
        if dup_ids_t:
            print(f"[case {case_num}] step {i} DUPLICATE target IDs: "
                  f"{dup_ids_t[:10]}")
        seen_tgt_ids.update(rows_tgt)

        # extract new-hit arrays
        x_new_t   = x_t[mask_new_t];    y_new_t   = y_t[mask_new_t]
        dx_new_t  = dx_t[mask_new_t];   dy_new_t  = dy_t[mask_new_t]
        sp_new_t  = sp_t[mask_new_t];   m_new_t   = m_t[mask_new_t]
        ang_new_t = ang_t[mask_new_t]

        m_ice_t = m_new_t * w_ice[layer_idx]
        m_reg_t = m_new_t - m_ice_t

        # angle split
        spike_t   = ang_new_t >  SPIKE_ANGLE_DEG
        curtain_t = ang_new_t <= SPIKE_ANGLE_DEG

        counted_flag_target[mask_new_t] = True

        # ========================
        # IMPACTOR
        # ========================
        x_p   = x_i[impactor_idx];     y_p   = y_i[impactor_idx]
        dx_p  = dxdt[impactor_idx];    dy_p  = dydt[impactor_idx]
        sp_p  = speed[impactor_idx];   m_p   = mass_tracer[impactor_idx]
        ang_p = angle_deg[impactor_idx]

        finite_i    = np.isfinite(x_p) & np.isfinite(y_p) & np.isfinite(dy_p)
        mask_full_i = (
            (y_p > 0.1) &
            (((x_p / 5.0)**2 + (y_p / 1.0)**2) > 1.0) &
            ((x_p**2 + y_p**2) < 10.0**2) &
            (dy_p > 0.0) &
            finite_i
        )
        mask_new_i = mask_full_i & (~counted_flag_impactor)

        rows_imp     = impactor_idx[mask_new_i]
        y0_imp_probe = y0[rows_imp]

        x_new_p   = x_p[mask_new_i];    y_new_p   = y_p[mask_new_i]
        dx_new_p  = dx_p[mask_new_i];   dy_new_p  = dy_p[mask_new_i]
        sp_new_p  = sp_p[mask_new_i];   m_new_p   = m_p[mask_new_i]
        ang_new_p = ang_p[mask_new_i]

        # angle split
        spike_p   = ang_new_p >  SPIKE_ANGLE_DEG
        curtain_p = ang_new_p <= SPIKE_ANGLE_DEG

        counted_flag_impactor[mask_new_i] = True

        # ========================
        # SAVE - four CSVs per timestep
        # ========================
        base = os.path.join(DATA_DIR, file_identifier)

        # --- target spike ---
        save_csv(
            f"{base}_target_spike_{i}.csv",
            np.column_stack((
                x_new_t[spike_t],    y_new_t[spike_t],
                dx_new_t[spike_t],   dy_new_t[spike_t],
                sp_new_t[spike_t],   m_new_t[spike_t],
                y0_probe[spike_t],   m_ice_t[spike_t],
                m_reg_t[spike_t],    ang_new_t[spike_t],
            )),
            header="x_pos, y_pos, dxdt, dydt, speed, mass, y0, m_ice, m_reg, angle_deg"
        )

        # --- target curtain ---
        save_csv(
            f"{base}_target_curtain_{i}.csv",
            np.column_stack((
                x_new_t[curtain_t],  y_new_t[curtain_t],
                dx_new_t[curtain_t], dy_new_t[curtain_t],
                sp_new_t[curtain_t], m_new_t[curtain_t],
                y0_probe[curtain_t], m_ice_t[curtain_t],
                m_reg_t[curtain_t],  ang_new_t[curtain_t],
            )),
            header="x_pos, y_pos, dxdt, dydt, speed, mass, y0, m_ice, m_reg, angle_deg"
        )

        # --- impactor spike ---
        save_csv(
            f"{base}_impactor_spike_{i}.csv",
            np.column_stack((
                x_new_p[spike_p],      y_new_p[spike_p],
                dx_new_p[spike_p],     dy_new_p[spike_p],
                sp_new_p[spike_p],     m_new_p[spike_p],
                y0_imp_probe[spike_p], ang_new_p[spike_p],
            )),
            header="x_pos, y_pos, dxdt, dydt, speed, mass, y0, angle_deg"
        )

        # --- impactor curtain ---
        save_csv(
            f"{base}_impactor_curtain_{i}.csv",
            np.column_stack((
                x_new_p[curtain_p],      y_new_p[curtain_p],
                dx_new_p[curtain_p],     dy_new_p[curtain_p],
                sp_new_p[curtain_p],     m_new_p[curtain_p],
                y0_imp_probe[curtain_p], ang_new_p[curtain_p],
            )),
            header="x_pos, y_pos, dxdt, dydt, speed, mass, y0, angle_deg"
        )

    print(f"=== Finished case {case_num}: {file_identifier} ===")


# --------------------------------
# MAIN
# --------------------------------
def main():
    #cases   = [21, 22, 23, 24]
    cases   = [1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17]
    n_procs = min(16, len(cases))
    print(f"Running {len(cases)} cases with {n_procs} parallel processes.")
    with Pool(processes=n_procs) as pool:
        pool.map(process_case, cases)


if __name__ == "__main__":
    main()
