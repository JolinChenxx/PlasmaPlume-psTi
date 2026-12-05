# Pulse-n source estimate (PREREG_psTi A7): declared brackets; **not a blind prediction** of the n-trend (A6)
Script `scripts/source/source_vs_n.py`. w0 = 31 µm, EOS-L, f_u = 1, v2 optics for the cell states. Figure: `vapour_vs_n.png`.

| P | bracket | vapour mass per pulse (×n = 1) at n = 2 / 3 / 5 / 10 | KE (×n = 1) at n = 10 | ⟨u_vap⟩ n = 1 → 10 (km/s) |
|---|---|---|---|---|
| 10 mW | incubation only | 1.08 / 1.13 / 1.18 / 1.26 | 1.12 | 2.62 → 2.34 |
| | A_sat/A1 1.5, n_L 10 | 1.19 / 1.34 / 1.57 / 1.97 | 2.03 | 2.62 → 2.68 |
| | A_sat/A1 2, n_L 3 | 1.73 / 2.27 / 2.93 / 3.55 | 4.60 | 2.62 → 3.24 |
| 30 mW | incubation only | 1.03 / 1.04 / 1.06 / 1.08 | 1.02 | 4.11 → 3.88 |
| | A_sat/A1 1.5, n_L 10 | 1.08 / 1.14 / 1.24 / 1.40 | 1.55 | 4.11 → 4.30 |
| | A_sat/A1 2, n_L 3 | 1.33 / 1.55 / 1.80 / 2.00 | 2.92 | 4.11 → 5.00 |

n = 1: 10 mW removes 0.100 ng (vapour fraction 0.45); 30 mW removes 0.426 ng (0.57).

## Reading
- **Incubation alone cannot make a weak first plume that then grows clearly:** +8–26% of vapour mass by n = 10, and almost no gain in kinetic energy.
- **A rising absorptance (LIPSS) can:** ×1.4–3.6 in vapour mass and ×1.5–4.6 in KE by n = 10, saturating once the ripples saturate. Light emission depends on temperature and density, so it should change even more steeply.
- The relative change is larger at 10 mW (near threshold) than at 30 mW. This prediction can be checked directly against the image series (after unblinding) and the measured reflectance.
- **What discriminates:** the 1030 nm reflectance of the spot after n = 1, 2, 5, 10, or the LIPSS depth from SEM/AFM. With them the bracket collapses to a single curve without free parameters (RCWA table + incubation law).
