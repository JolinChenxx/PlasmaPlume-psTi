# data/thermo: NASA Glenn thermodynamic data (CEA thermo.inp)
- **src/thermo.inp:** downloaded 2026-12-05 (user approval in chat) from https://raw.githubusercontent.com/nasa/cea/main/data/thermo.inp (official NASA CEA repository). Unmodified; read as data only.
  - SHA-256 `fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363`.
- **Format:** McBride, Zehe & Gordon, NASA/TP-2002-211556 (9-coefficient polynomials).
- **Use (ps-Ti6Al4V, review_ps_ti):** gas-phase Ti, Ti+, TiO, TiO2, AL, AL+, ALO, V, VO and the air species for the Ti6Al4V–air LTE tables with oxide chemistry.
  - Species names in the file are case-sensitive: Al appears as `AL`.
