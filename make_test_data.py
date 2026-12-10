"""Generates a synthetic acetic acid titration with realistic sampling and
noise, so the analysis can be checked against known true values.

True values: 25.00 mL of 0.0984 M CH3COOH, 0.1000 M NaOH, pKa 4.76
-> true end point 24.60 mL.
"""

import numpy as np
from titration import ph_weak_acid

rng = np.random.default_rng(7)

Va, Ca, Cb, pKa = 25.00, 0.0984, 0.1000, 4.76

# coarse steps far from the end point, 0.10 mL steps close to it,
# the way the titration is actually done in lab
V = np.concatenate([
    np.arange(0, 22, 1.0),
    np.arange(22, 24, 0.5),
    np.arange(24, 25.6, 0.1),
    np.arange(26, 31, 1.0),
])
pH = ph_weak_acid(V, Ca, Va, Cb, 10**-pKa)
pH += rng.normal(0, 0.02, size=pH.size)   # pH meter noise
V_read = V + rng.normal(0, 0.01, size=V.size)  # burette reading error
V_read[0] = 0.0

np.savetxt("data/acetic_acid_simulated.csv", np.column_stack([V_read, pH]),
           delimiter=",", header="V_NaOH_mL,pH", comments="", fmt="%.2f")
print(f"wrote {len(V)} points")
