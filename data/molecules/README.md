# data/molecules: band-b molecular emission and absorption tables (ps-Ti6Al4V)
Built by scripts/build_band_molecules.py from ExoMol line lists downloaded 2026-12-05 with the user's approval. The raw files (TiO 305 MB, AlO 33 MB, bz2) are kept outside the repo; their SHA-256 values are in the *.json files.

| table | dataset | transitions in 18,500–21,050 cm⁻¹ | check |
|---|---|---|---|
| TiO_band_b.npz | 48Ti-16O Toto (McKemmish et al. 2019), v20240509 | see json | brightest bins at 3000 K: 516.7–517.0 nm (air), the α-system (0,0) head at 516.7 nm |
| AlO_band_b.npz | 27Al-16O ATP (Patrascu et al. 2015) | 420,001 | B–X Δv = −1 head at 507.9 nm (air) |

- **Contents:** T 1000–8000 K (step 250); 0.02 nm air-wavelength bins over 476–540 nm; Q(T); thin emission per molecule (W sr⁻¹ nm⁻¹); bin-averaged absorption cross-section (m², with stimulated emission).
- **Limitations, declared:** main isotopologue only; bin averaging is valid for optically thin or weakly absorbing columns. The imaging must report the band optical depth.
