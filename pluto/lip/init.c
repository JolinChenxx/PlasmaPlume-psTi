/* init.c -- lipsim v0: ambient air at rest; physics in LipSource (split_source.c). */
#include "lip_glue.h"

static double rho_amb = -1.0;

static double ambient_density(void)
{
  /* rho such that p(rho, T_AMB, Y=0) = P_AMB (bisection in log rho on the table) */
  double lo = -5.0, hi = 3.0;
  lip_init();
  for (int it = 0; it < 200; it++) {
    double mid = 0.5 * (lo + hi);
    double p = lip_eos_p(&lip_eos, pow(10.0, mid), g_inputParam[T_AMB], 0.0);
    if (p > g_inputParam[P_AMB]) hi = mid; else lo = mid;
  }
  return pow(10.0, 0.5 * (lo + hi));
}

void Init(double *v, double x1, double x2, double x3)
{
  (void)x1; (void)x2; (void)x3;
  if (rho_amb < 0.0) rho_amb = ambient_density();
  for (int nv = 0; nv < NVAR; nv++) v[nv] = 0.0;   /* v1x4 fix: vx3 (COMPONENTS 3) was left unset; wall cells took stack garbage */
  v[RHO] = rho_amb / LIP_RHO_SI;
  v[VX1] = 0.0;
  v[VX2] = 0.0;
  v[PRS] = g_inputParam[P_AMB] / LIP_PRS_SI;
  v[TRC] = 0.0;
#if NTRACER > 1
  v[TRC + 1] = 0.0;
#endif
}

/* v1y far-field continuation (PREREG 2026-11-30 'long-time shock'): if remap_in/remap.txt exists, the primitive fields
 * are read from remap_in/<var>.dbl on remap_in/grid0.out (written by scripts/farfield_setup.py, conservative average of
 * an earlier run's snapshot) and the clock starts at that snapshot's time. Without the file nothing changes (= v1x). */
void InitDomain(Data *d, Grid *grid)
{
  FILE *fp = fopen("remap_in/remap.txt", "r");
  if (fp == NULL) return;
  double t0 = 0.0;
  if (fscanf(fp, "%lf", &t0) != 1) { fclose(fp); printLog("! v1y: remap_in/remap.txt unreadable\n"); QUIT_PLUTO(1); }
  fclose(fp);
  const char *names[] = {"rho", "vx1", "vx2", "prs", "tr1", "tr2"};
  int vars[] = {RHO, VX1, VX2, PRS, TRC, TRC + 1};
  int nv = (NTRACER > 1) ? 6 : 5;
  int i, j, k;
  for (int n = 0; n < nv; n++) {
    char fn[64];
    sprintf(fn, "remap_in/%s.dbl", names[n]);
    int id = InputDataOpen(fn, "remap_in/grid0.out", "little", 0, CENTER);
    DOM_LOOP(k, j, i) d->Vc[vars[n]][k][j][i] = InputDataInterpolate(id, grid->x[IDIR][i], grid->x[JDIR][j], grid->x[KDIR][k]);
    InputDataClose(id);
  }
  g_time = t0;
  print("> v1y: initial state read from remap_in/, t0 = %g\n", t0);
}

void Analysis(const Data *d, Grid *grid) { lip_analysis(d, grid); }

/* v1x crater + melt crown (PREREG 2026-11-30 'crater collimation'). The z = 0 face of the domain is the crater floor.
 * Solid: (r >= R_c and z < D) or (R_c <= r < R_c + W and z < D + h(t)), with h(t) the measured spatter-top height on the
 * solver clock (lip_tables/crown.txt: t_ns h_um). Solid cells mirror the nearest fluid cell across the nearest wall face
 * with the normal velocity reversed (reflective wall) and are flagged as internal boundary. */
static int crown_n = -1;
static double crown_t[1024], crown_h[1024];

static double crown_height(double t_ns)
{
  if (crown_n < 0) {
    crown_n = 0;
    FILE *fp = fopen("lip_tables/crown.txt", "r");
    if (fp != NULL) {
      while (crown_n < 1024 && fscanf(fp, "%lf %lf", &crown_t[crown_n], &crown_h[crown_n]) == 2) crown_n++;
      fclose(fp);
    }
    if (crown_n == 0) { printLog("! v1x: CROWN_ON but lip_tables/crown.txt missing or empty\n"); QUIT_PLUTO(1); }
  }
  if (t_ns <= crown_t[0]) return crown_h[0];
  for (int n = 1; n < crown_n; n++)
    if (t_ns <= crown_t[n]) return crown_h[n - 1] + (crown_h[n] - crown_h[n - 1]) * (t_ns - crown_t[n - 1]) / (crown_t[n] - crown_t[n - 1]);
  return crown_h[crown_n - 1];
}

/* v1x3 (review_1202 N2): growing crater. lip_tables/crater.txt holds t_ns D_um R_um from the target model's melt history
 * (lipsim.target.build melt_history.csv, written by lipsim.batch); depth, radius and crown wall thickness (= depth) follow it. */
static int crater_n = -1;
static double crater_t[4096], crater_D[4096], crater_R[4096];

/* v1x3 is on when lip_tables/crater.txt exists (PLUTO allows at most 32 user parameters, so no new ini parameter) */
static int crater_dyn(void)
{
  static int on = -1;
  if (on < 0) { FILE *fp = fopen("lip_tables/crater.txt", "r"); on = (fp != NULL); if (fp) fclose(fp); if (on) print("> v1x3: growing crater from lip_tables/crater.txt\n"); }
  return on;
}

static void crater_geom(double t_ns, double *D, double *R)
{
  if (crater_n < 0) {
    crater_n = 0;
    FILE *fp = fopen("lip_tables/crater.txt", "r");
    if (fp != NULL) {
      while (crater_n < 4096 && fscanf(fp, "%lf %lf %lf", &crater_t[crater_n], &crater_D[crater_n], &crater_R[crater_n]) == 3) crater_n++;
      fclose(fp);
    }
    if (crater_n == 0) { printLog("! v1x3: lip_tables/crater.txt empty or unreadable\n"); QUIT_PLUTO(1); }
  }
  if (t_ns <= crater_t[0]) { *D = crater_D[0]; *R = crater_R[0]; return; }
  for (int n = 1; n < crater_n; n++)
    if (t_ns <= crater_t[n]) {
      double f = (t_ns - crater_t[n - 1]) / (crater_t[n] - crater_t[n - 1]);
      *D = crater_D[n - 1] + f * (crater_D[n] - crater_D[n - 1]);
      *R = crater_R[n - 1] + f * (crater_R[n] - crater_R[n - 1]);
      return;
    }
  *D = crater_D[crater_n - 1]; *R = crater_R[crater_n - 1];
}

static int solid_w(double r, double dr, double z, double t_ns);
int lip_is_solid(double r, double z, double t_ns) { return solid_w(r, 0.0, z, t_ns); }
int lip_solid_ij(Grid *grid, int i, int j) { return solid_w(grid->x[IDIR][i], grid->dx[IDIR][i], grid->x[JDIR][j], g_time); }

static int solid_w(double r, double dr, double z, double t_ns)
{
  if (g_inputParam[CROWN_ON] < 0.5) return 0;
  /* geometry at t_ns, cached (called per cell and per conduction face) */
  static double tc = -1.0e300, D, Rc, W, H;
  if (t_ns != tc) {
    tc = t_ns;
    D = g_inputParam[CRATER_D]; Rc = g_inputParam[CRATER_R]; W = g_inputParam[CROWN_W];
    if (crater_dyn()) { crater_geom(t_ns, &D, &Rc); W = D; }
    H = (g_inputParam[CROWN_TB] > 0.0 && t_ns >= g_inputParam[CROWN_TB]) ? 0.0 : crown_height(t_ns);  /* v1x2 breakup */
  }
  if (crater_dyn()) {
    /* v1x3b (2026-12-02 fix): a growing RING wall R(t) <= r < R(t)+W(t), W = D, on a flat surface. The outer surface is
       not raised, so no gas is overwritten outside the rim (v1x3 deleted a 0.7 um air layer over the whole floor).
       v1x4 (num): a rim thinner than the local cell is widened to one cell (W >= dr), so the ring never flickers on and
       off between cell centres while R(t) grows. */
    double Wd = (W < dr) ? dr : W;
    if (g_inputParam[CROWN_W] < 0.0) {   /* T063 (PREREG 2026-12-03): sunk crater, solid for all r >= R(t) below D(t); CROWN_W < 0 is the switch */
      if (D <= 0.0 || Rc <= 0.0 || r < Rc) return 0;
      return z < D + ((r < Rc + Wd) ? H : 0.0);
    }
    if (D <= 0.0 || Rc <= 0.0 || r < Rc || r >= Rc + Wd) return 0;
    return z < D + H;
  }
  if (r < Rc) return 0;
  if (z < D) return 1;
  return (r < Rc + W && z < D + H);
}

/* v1x4: a conduction / Cu-diffusion face (direction dir, between cells i and i+1 of the current sweep line g_i or g_j)
 * that touches a wall cell carries no flux: the walls are adiabatic and impermeable, as the former mirror cells were. */
int lip_wall_face(int dir, int i, Grid *grid)
{
  if (g_inputParam[CROWN_ON] < 0.5) return 0;
  if (dir == IDIR) return lip_solid_ij(grid, i, g_j) || lip_solid_ij(grid, i + 1, g_j);
  return lip_solid_ij(grid, g_i, i) || lip_solid_ij(grid, g_i, i + 1);
}

/* v1x4 (2026-12-02): conservative walls.
 * Solid cells are flagged FLAG_INTERNAL_BOUNDARY (no update; PLUTO's INTERNAL_BOUNDARY_REFLECT mirrors the fluid states into
 * them per sweep, so the normal mass flux at a wall face is zero) and hold cold ambient air (no light, constant mass).
 * A cell that turns solid while the wall grows (crown height, growing crater) first hands its mass, Cu, momentum and total
 * energy to the first fluid cell above it in its column (same rank: full z columns per rank), so nothing is deleted.
 * A cell released by the wall keeps the cold ambient air it held (no Cu is created). wall_update() runs at the first call
 * of each new time: the start of the hydro step (Boundary, before PrimToCons) or the end of LipSource, whichever comes
 * first; both work on Vc, from which PLUTO rebuilds Uc. Pushed totals are booked in lip_wall_pushed[] (diagnostic). */
static unsigned char **solid_prev = NULL;
double lip_wall_pushed[3] = {0.0, 0.0, 0.0};   /* mass, Cu mass, total energy handed over (code units x 2pi-free volume) */

static void wall_update(const Data *d, Grid *grid)
{
  static double t_done = -1.0;
  int i, j, k = 0, nv;
  double v0[NVAR];
  if (solid_prev == NULL) {
    solid_prev = ARRAY_2D(NX2_TOT, NX1_TOT, unsigned char);
    for (j = 0; j < NX2_TOT; j++) for (i = 0; i < NX1_TOT; i++) solid_prev[j][i] = 0;
  }
  int first = (t_done < 0.0), fresh = (g_time != t_done);   /* first call (initial Boundary): walls exist from the start, nothing to hand over */
  t_done = g_time;
  TOT_LOOP(k, j, i) {
    int s = lip_solid_ij(grid, i, j);
    if (s && !solid_prev[j][i] && fresh && !first && i >= IBEG && i <= IEND && j >= JBEG && j <= JEND) {
      int jj = j + 1;
      while (jj <= JEND && lip_solid_ij(grid, i, jj)) jj++;
      if (jj <= JEND) {
        static double **vp = NULL, **up = NULL; static uint16_t fl[2];
        if (vp == NULL) { vp = ARRAY_2D(2, NVAR, double); up = ARRAY_2D(2, NVAR, double); }
        NVAR_LOOP(nv) { vp[0][nv] = d->Vc[nv][k][j][i]; vp[1][nv] = d->Vc[nv][k][jj][i]; }
        PrimToCons(vp, up, 0, 1);
        double V0 = grid->dV[k][j][i], V1 = grid->dV[k][jj][i];
        lip_wall_pushed[0] += up[0][RHO] * V0; lip_wall_pushed[1] += up[0][TRC] * V0; lip_wall_pushed[2] += up[0][ENG] * V0;
        NVAR_LOOP(nv) up[1][nv] = (up[1][nv] * V1 + up[0][nv] * V0) / V1;
        fl[1] = 0;
        ConsToPrim(up, vp, 1, 1, fl);
        NVAR_LOOP(nv) d->Vc[nv][k][jj][i] = vp[1][nv];
      }
    }
    if (fresh) solid_prev[j][i] = (unsigned char)s;
    if (s) {
      d->flag[k][j][i] |= FLAG_INTERNAL_BOUNDARY;
      Init(v0, grid->x[IDIR][i], grid->x[JDIR][j], 0.0);
      NVAR_LOOP(nv) d->Vc[nv][k][j][i] = v0[nv];
    } else {
      d->flag[k][j][i] &= ~FLAG_INTERNAL_BOUNDARY;
    }
  }
}

void UserDefBoundary(const Data *d, RBox *box, int side, Grid *grid)
{
  (void)box;
  if (side != 0 || g_inputParam[CROWN_ON] < 0.5) return;
  wall_update(d, grid);
}

/* End of every LipSource step: same wall update (sources are already skipped in solid cells). */
void lip_apply_walls(Data *d, Grid *grid)
{
  if (g_inputParam[CROWN_ON] < 0.5) return;
  wall_update(d, grid);
}
