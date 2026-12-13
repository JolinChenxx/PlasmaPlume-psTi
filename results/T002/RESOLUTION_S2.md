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
