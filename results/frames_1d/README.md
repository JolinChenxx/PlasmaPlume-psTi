# Frame sequence of one source run (for presentation)
`scripts/source/frames_1d.py 1.99`: single pulse at the ring centre of 30 mW, w0 = 31 µm (F0 = 1.99 J/cm²), 1030 nm, 10 ps.
- Model: first-principles 1D two-temperature hydrodynamics (EOS-L A2, v2 optics). Energy closure 5e-4.
- Removal depth by 0.5 ns: 28.8 nm. This model fails G1 (removal ×0.3–0.5 of the measured value), so the downstream source is the semi-empirical source A (`results/source_A/`; vapour at t_h = 0.5 ns in `handoff_vapour_th.png`).
- Frames: t = −10, 0, 10, 20, 50, 100, 200, 500 ps (t = 0 at the pulse peak).
- Not a plume image: the 0–800 ns plume needs the P2 (PLUTO) run, which has not been made yet.
