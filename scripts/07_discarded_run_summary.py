#!/usr/bin/env python3
"""Summarise the discarded 4 fs / hydrogen-mass-repartitioned production run
from the files kept in results/discarded_4fs_hmr_run/ and write summary.json."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / "results" / "discarded_4fs_hmr_run"
e = pd.read_csv(D / "energies.csv")
c = e.conserved_energy_kJ_mol
t = e.temperature_K
warnings = len(re.findall(r"LINCS WARNING", (D / "stderr_lincs_warnings.log").read_text()))
summary = {
    "simulated_ps": float(e.time_ps.iloc[-1]),
    "time_step_ps": 0.004,
    "lincs_warnings": warnings,
    "temperature_first_frame_K": float(t.iloc[0]),
    "temperature_mean_K": float(t.mean()),
    "temperature_sd_K": float(t.std()),
    "temperature_sd_K_excluding_first_frame": float(t.iloc[1:].std()),
    "conserved_energy_first_kJ_mol": float(c.iloc[0]),
    "conserved_energy_last_kJ_mol": float(c.iloc[-1]),
    "conserved_energy_change_kJ_mol": float(c.iloc[-1] - c.iloc[0]),
    "conserved_energy_drift_per_ns_kJ_mol": float(np.polyfit(e.time_ps / 1000, c, 1)[0]),
}
(D / "summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
