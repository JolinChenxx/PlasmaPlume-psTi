# Resolution check, 30 mW (M1), 10–40 ns, filter b, in focus (PREREG A8.1 §7, A8.4)
Integrated band radiance (sum over pixels, W m⁻² sr⁻¹ · px), S2 cells 1 / 0.5 / 0.25 µm (c / m / f):

| t (ns) | sa: m/c | sa: f/m | thin: m/c | thin: f/m |
|---|---|---|---|---|
| 10 | 1.210 | 1.130 | 0.856 | 0.892 |
| 20 | 1.191 | 1.131 | 0.950 | 0.989 |
| 30 | 1.182 | 1.118 | 1.019 | 1.088 |
| 40 | 1.238 | 1.144 | 1.128 | 1.157 |

Reading:
- **Not converged within the 5% criterion.** The self-absorbed brightness changes by 13–14% between 0.5 and 0.25 µm, down from 18–24% between 1 and 0.5 µm.
- **The change is monotone and shrinks with refinement:** increment ratio ≈ 0.6, apparent order ≈ 0.7.
- A Richardson-type estimate puts the grid-converged sa brightness about 20% above the fine member. This is labelled as an estimate (A8.4), not used as a result.
- **Plume shape and front position are stable across the three grids.** The front differs by ≤ one camera pixel (10.7 µm) at every delay.
- The plume is optically thick in band b: sa/thin ≈ 1/40 at these times. The brightness comes from a thin hot boundary layer, which explains the slow convergence.

10 mW (M2), sa, fine/standard integrated radiance at 10/20/30/40 ns: 1.213, 1.236, 1.253, 1.259.

30 mW (M1), S3 (50–800 ns), sa integrated radiance, standard/coarse and fine/standard:

| t (ns) | m/c | f/m |
|---|---|---|
| 50 | 1.254 | 1.143 |
| 60 | 1.252 | 1.164 |
| 80 | 1.285 | 1.189 |
| 100 | 1.339 | 1.244 |
| 120 | 1.312 | 1.296 |
| 150 | 1.362 | 1.301 |
| 200 | 1.429 | 1.243 |
| 250 | 1.427 | 1.183 |
| 300 | 1.381 | 1.174 |
| 400 | 1.290 | 1.113 |
| 500 | 1.318 | 1.036 |
| 600 | 1.296 | 1.006 |
| 700 | 1.262 | 0.980 |
| 800 | 1.173 | 1.029 |

10 mW (M2), S3 (50–800 ns), sa integrated radiance fine/standard: 50 ns 1.260, 60 ns 1.282, 80 ns 1.332, 100 ns 1.402, 120 ns 1.419, 150 ns 1.417, 200 ns 1.304, 250 ns 1.172, 300 ns 1.098, 400 ns 0.908, 500 ns 0.992, 600 ns 0.964, 700 ns 0.924, 800 ns 0.962.
