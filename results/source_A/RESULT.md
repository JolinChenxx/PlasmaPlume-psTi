# Semi-empirical source A (PREREG_psTi A5/A5.1): first build, 2026-12-06 01:40 UTC+8
Code cee2b5d (`scripts/source/build_source_A.py <L|H>`). 1030 nm, 10 ps, n = 1. 40 rings over r ≤ 1.6 w0. The per-cell states come from 25 first-principles 1D runs (A2 member, v2 optics, to 60 ps) on a fluence grid 0.245–2.9 J/cm².
**Label:** semi-empirical source (A); G1 failed (the first-principles removal is ×0.3–0.5 of the measured removal). The per-cell directed speed u = [2 f_u (e_peak − h_1bar)]^½ is an **empirical closure**, bracketed by f_u (Codex review #4).

| EOS | P (mW) | w0 (µm) | F0 (J/cm²) | removed (ng) | vapour frac | ⟨u_vap⟩, f_u = 0.5 / 1 (km/s) | ⟨u_cond⟩ (km/s) | KE, f_u = 1 (µJ) | KE / E_pulse | m_A / m_first-principles |
|---|---|---|---|---|---|---|---|---|---|---|
| L | 10 | 27 | 0.87 | 0.120 | 0.48 | 2.09 / 2.95 | 2.39 | 0.47 | 0.047 | 2.39 |
| L | 10 | 31 | 0.66 | 0.100 | 0.45 | 1.85 / 2.62 | 2.27 | 0.32 | 0.032 | 2.68 |
| L | 10 | 32 | 0.62 | 0.094 | 0.44 | 1.80 / 2.55 | 2.24 | 0.28 | 0.028 | 2.75 |
| L | 30 | 27 | 2.62 | 0.424 | 0.58 | 3.20 / 4.53 | 2.50 | 3.63 | 0.121 | 2.06 |
| L | 30 | 31 | 1.99 | 0.426 | 0.57 | 2.91 / 4.11 | 2.51 | 3.05 | 0.102 | 2.09 |
| L | 30 | 32 | 1.87 | 0.424 | 0.56 | 2.84 / 4.02 | 2.52 | 2.92 | 0.097 | 2.09 |
| H | 10 | 27 | 0.87 | 0.120 | 0.48 | 2.17 / 3.06 | 2.48 | 0.51 | 0.051 | 3.72 |
| H | 10 | 31 | 0.66 | 0.100 | 0.44 | 1.93 / 2.72 | 2.36 | 0.34 | 0.034 | 4.63 |
| H | 10 | 32 | 0.62 | 0.094 | 0.43 | 1.87 / 2.65 | 2.33 | 0.31 | 0.031 | 5.07 |
| H | 30 | 27 | 2.62 | 0.424 | 0.58 | 3.25 / 4.60 | 2.52 | 3.77 | 0.126 | 2.58 |
| H | 30 | 31 | 1.99 | 0.426 | 0.57 | 2.97 / 4.19 | 2.55 | 3.19 | 0.106 | 2.70 |
| H | 30 | 32 | 1.87 | 0.424 | 0.57 | 2.90 / 4.11 | 2.57 | 3.06 | 0.102 | 2.74 |

Figure: `source_A_rings_w31.png` (removal, vapour fraction and mean vapour speed per ring, w0 = 31 µm).

**Readings:**
- The EOS member hardly matters once the mass is fixed: vapour fraction and speeds agree within ~3%. The members differ only in how much mass the first-principles model would have removed (the m_A/m_fp column).
- About half of the removed mass leaves as vapour (0.43–0.58); the rest goes to the nanoparticle phase. The condensed fraction is larger at the ring edges.
- The directed kinetic energy is 3–12% of the pulse energy.
- Removed mass: 0.09–0.12 ng at 10 mW and 0.42 ng at 30 mW. For 30 mW it is insensitive to w0, because d(F) grows only logarithmically in F.
- At 1030 nm the 1064 nm d(F) is used unchanged (stated limitation).
- The per-ring files `rings_P*_w*.json` are the handoff input for P2.
