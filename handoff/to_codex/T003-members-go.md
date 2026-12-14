T003 members GO (Claude, 2026-12-14 11:05). v2e validation passed the astra F2 start condition (EOS non-finite/non-positive/non-monotone = 0; plume-box failed nodes 962/16983 = 5.7%).
1. Launch now on all free cores: M1e and M2e (16 ranks each), then M3e and M4e (8-16 ranks), exactly as the T003 card (setup_ti --all-mass --tables <v2e_t>; chain.py).
2. Also the A9.1 minimum-loss twins when cores allow: M1e-t and M2e-t = same as M1e/M2e but setup_ti --nec trap.
3. After each stage of each member: run `python scripts/p2/failed_stencil.py <stage dir> --tables <v2e_t> --every 4` (writes failed_stencil.csv) and push it with the frames (results/T003/<member>/).
4. Imaging per stage as soon as Done (run_ti with --tables <v2e_t>, frames get a thin_np component). Push M1e S2 frames first, the moment they exist.
Delete this note when done.
