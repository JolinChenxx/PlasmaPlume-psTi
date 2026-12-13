"""ps-Ti imaging chain (lipsim.image.forward_ti, run_ti): analytic transfer limits, line list, EOS inverse, end to end."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from lipsim.image import forward_ti as fw  # noqa: E402
from lipsim.image import run_ti  # noqa: E402

TABLES = ROOT / "runs" / "tables" / "psTi_tables_v1"
pytestmark = pytest.mark.skipif(not (TABLES / "eos.bin").exists(), reason="psTi tables not present")


@pytest.fixture(scope="module")
def tab():
    return fw.TablesTi(TABLES)


def _band_emissivity(tab, rho, T, Y, filt, n=4001):
    """Independent thin band emissivity [W/m^3/sr] of a uniform cell: lines from pop.bin, continuum integrated finely."""
    lmin, lmax = (filt[0] - filt[1]) * 1e-9, (filt[0] + filt[1]) * 1e-9
    bl = fw.band_lines(filt[0] - filt[1], filt[0] + filt[1])
    r, t, y = np.array([rho]), np.array([T]), np.array([Y])
    kT = fw.K_B * T
    dchi = tab("dchi_eV", r, t, y)[0]
    jl = 0.0
    for i in range(len(bl)):
        if bl.Eu[i] >= bl.chi[i] - (bl.z[i] + 1) * dchi:
            continue
        nq = tab(f"nQ_{bl.el[i]}{bl.z[i]}", r, t, y)[0]
        jl += fw.H * fw.C / bl.wl[i] * bl.A[i] * nq * bl.gu[i] * np.exp(-bl.Eu[i] * fw.E_CH / kT) / (4 * np.pi)
    ne = tab("ne", r, t, y)[0]
    zn = sum(z * z * tab(f"n_{el}+{z}", r, t, y)[0] for el, z in fw.CONT_IONS)
    q = ne - sum(z * tab(f"n_{el}+{z}", r, t, y)[0] for el, z in fw.CONT_IONS)
    zn += max(q, 0.0)
    lam = np.linspace(lmin, lmax, n)
    # Kramers–Unsöld below every edge: j_λ = K(ν) n_e Σ Z² n_z · 2hc²/λ⁵ (independent of the Boltzmann factor)
    jc = fw.kramers_K(fw.C / lam, T) * ne * zn * 2 * fw.H * fw.C ** 2 / lam ** 5
    return jl, np.trapezoid(jc, lam)


def test_thin_uniform_cylinder_equals_chord_integral(tab):
    filt = (510.0, 12.0)
    R = 200e-6
    r_edges = np.linspace(0, 300e-6, 61)                      # R is a shell edge
    rc = 0.5 * (r_edges[1:] + r_edges[:-1])
    rho0, T0, Y0 = 1e-3, 9000.0, 0.8
    inside = rc < R
    rho = np.where(inside, rho0, 1e-6)[None]
    T = np.where(inside, T0, 300.0)[None]
    Y = np.where(inside, Y0, 0.0)[None]
    x = np.linspace(-250e-6, 250e-6, 21)
    out = fw.band_image(r_edges, rho, T, Y, tab, filt, x, modes=("thin",))["thin"]
    jl, jc = _band_emissivity(tab, rho0, T0, Y0, filt)
    L = 2 * np.sqrt(np.clip(R ** 2 - x ** 2, 0, None))
    assert jl > 0 and jc > 0
    np.testing.assert_allclose(out["lines"][0], jl * L, rtol=1e-6, atol=1e-12 * jl * R)
    np.testing.assert_allclose(out["continuum"][0], jc * L, rtol=2e-3, atol=1e-12 * jc * R)
    np.testing.assert_allclose(out["total"][0], out["lines"][0] + out["continuum"][0], rtol=1e-12)


def test_selfabsorbed_equals_thin_for_dilute_plasma(tab, monkeypatch):
    r_edges = np.linspace(0, 300e-6, 61)
    rc = 0.5 * (r_edges[1:] + r_edges[:-1])
    T = (5000 + 5000 * np.exp(-(rc / 100e-6) ** 2))[None]
    rho = np.full_like(T, 1e-7)
    Y = np.full_like(T, 0.5)
    x = np.linspace(-250e-6, 250e-6, 11)
    o = fw.band_image(r_edges, rho, T, Y, tab, (515.0, 5.0), x)
    np.testing.assert_allclose(o["sa"]["total"], o["thin"]["total"], rtol=3e-3)
    # same with every line and the continuum forced through the exact (grid + formal solution) path
    monkeypatch.setattr(fw, "TAU_THIN", 0.0)
    e = fw.band_image(r_edges, rho, T, Y, tab, (515.0, 5.0), x)
    np.testing.assert_allclose(e["sa"]["total"], o["thin"]["total"], rtol=3e-3)


def test_formal_uniform_sphere_and_opaque_limit():
    R = 100e-6
    r_edges = np.linspace(0, 200e-6, 801)
    rc = 0.5 * (r_edges[1:] + r_edges[:-1])
    x = np.linspace(-90e-6, 90e-6, 13)
    for kappa in (1e-2, 1e2, 1e5, 1e9):
        kap = np.where(rc < R, kappa, 0.0)[:, None]
        S = np.where(rc < R, 1.0, 0.0)[:, None]
        I = fw._formal(kap, S, fw.chord_matrix(r_edges, x))[:, 0]
        exact = -np.expm1(-2 * kappa * np.sqrt(R ** 2 - x ** 2))
        np.testing.assert_allclose(I, exact, rtol=0.02, atol=1e-9)
    # an opaque cold inner core must not erase a hot outer emitting shell in front (ns fix 8abba110)
    kap = np.where(rc < 50e-6, 1e12, np.where(rc < R, 1e3, 0.0))[:, None]
    S = np.where(rc < 50e-6, 0.0, np.where(rc < R, 1.0, 0.0))[:, None]
    I = fw._formal(kap, S, fw.chord_matrix(r_edges, np.array([0.0])))[0, 0]
    assert abs(I - (-np.expm1(-1e3 * 50e-6))) < 1e-3


def test_selfabsorbed_bounded_by_thin_and_opaque_slab_is_blackbody(tab):
    filt = (510.0, 12.0)
    # non-uniform plume: SA <= thin (tolerance: line-grid quadrature in faint rays)
    r_edges = np.linspace(0, 200e-6, 41)
    rc = 0.5 * (r_edges[1:] + r_edges[:-1])
    zc = np.array([0.0, 1.0])[:, None]
    T = 400 + 11000 * np.exp(-(rc / 80e-6) ** 2) * (1 - 0.3 * zc)
    rho = 0.05 + 0.3 * np.exp(-(rc / 60e-6) ** 2) + 0 * zc
    Y = np.exp(-(rc / 90e-6) ** 2) + 0 * zc
    x = np.linspace(-180e-6, 180e-6, 9)
    o = fw.band_image(r_edges, rho, T, Y, tab, filt, x)
    sa, th = o["sa"]["total"], o["thin"]["total"]
    assert np.all(sa <= th * (1 + 5e-3) + 1e-9 * th.max())
    assert sa.sum() < 0.5 * th.sum()                                # this plume is optically thick in lines
    np.testing.assert_allclose(o["sa"]["total"], o["sa"]["lines"] + o["sa"]["continuum"], rtol=1e-12)
    # opaque uniform slab: emergent band radiance -> ∫ B_λ dλ over the filter
    T0 = 15000.0
    r_edges = np.linspace(0, 5e-3, 51)
    rho = np.full((1, 50), 30.0)
    o = fw.band_image(r_edges, rho, np.full((1, 50), T0), np.full((1, 50), 1.0), tab, filt, np.array([0.0]))
    lam = np.linspace(498e-9, 522e-9, 2001)
    bb = np.trapezoid(fw.planck_lambda(lam, T0), lam)
    assert o["sa"]["total"][0, 0] == pytest.approx(bb, rel=5e-3)
    assert o["sa"]["total"][0, 0] <= o["thin"]["total"][0, 0]


def test_band_b_contains_strong_ti_i_lines():
    bl = fw.band_lines(498.0, 522.0)
    ti1 = np.array([w for w, e, z in zip(bl.wl * 1e9, bl.el, bl.z) if e == "Ti" and z == 0])
    for wl in (498.2, 499.1, 500.7, 503.9, 517.4, 519.3, 521.0):
        assert np.min(np.abs(ti1 - wl)) < 0.07, wl  # list values rounded to 0.1 nm (503.84 nm)
    assert {"Ti", "Al", "V", "N", "O", "Ar"} >= set(bl.el)
    assert np.all((bl.wl >= 498e-9) & (bl.wl <= 522e-9))
    assert bl.mass[bl.el.index("Ti")] == pytest.approx(47.867 * fw.AMU)


def test_T_from_p_round_trip(tab):
    rng = np.random.default_rng(1)
    ax = tab.axes
    n = 2000
    lr = rng.uniform(ax[0][0], ax[0][-1], n)
    lt = rng.uniform(ax[1][1], ax[1][-2], n)
    Y = rng.uniform(0, 1, n)
    Y[:50] = 0.0
    Y[50:100] = 1.0
    p = tab.p_of(10 ** lr, 10 ** lt, Y)
    T, flag = tab.T_from_p(10 ** lr, p, Y)
    ok = flag == 0
    assert ok.mean() > 0.99
    np.testing.assert_allclose(np.log10(T[ok]), lt[ok], atol=1e-9)
    T2, f2 = tab.T_from_p(np.array([1.0, 1.0, 1.0]), np.array([-1.0, 1e-30, 1e30]), np.array([0.5, 0.5, 0.5]))
    assert list(f2) == [3, 1, 2]
    np.testing.assert_allclose(T2, [10 ** ax[1][0], 10 ** ax[1][0], 10 ** ax[1][-1]])


def test_code_units_from_headers():
    u = run_ti.code_units()
    assert u["rho"] == pytest.approx(1.0)
    assert u["len"] == pytest.approx(1e-6)
    assert u["time"] == pytest.approx(1e-9)
    assert u["prs"] == pytest.approx(1e6)


def test_gate_frames_exact_for_linear_history():
    ts = np.array([0.0, 4e-9, 12e-9, 25e-9])
    fr = [np.full((2, 2), 1.0 + t * 1e9) for t in ts]
    f, mode = run_ti.gate_frames(ts, fr, 5e-9, 10e-9)
    assert mode == "exact"
    np.testing.assert_allclose(f, 1.0 + 10.0)                    # mean of 1 + t over [5, 15] ns


def _write_pluto(d, tab, units):
    nr, nz = 16, 24
    dr = 6.0                                                       # code units (µm)
    re = np.arange(nr + 1) * dr
    ze = np.arange(nz + 1) * dr
    with open(d / "grid.out", "w") as fh:
        fh.write("# GEOMETRY: CYLINDRICAL\n")
        for e in (re, ze, np.array([0.0, 1.0])):
            fh.write(f"{len(e) - 1}\n")
            for i in range(len(e) - 1):
                fh.write(f" {i + 1}  {e[i]:.12e}  {e[i + 1]:.12e}\n")
    rc = 0.5 * (re[1:] + re[:-1])
    zc = 0.5 * (ze[1:] + ze[:-1])
    Z, R = np.meshgrid(zc, rc, indexing="ij")
    lines = []
    for n, t_code in enumerate((10.0, 20.0)):
        dd = np.sqrt(R ** 2 + (Z - 30.0 - t_code) ** 2)
        T = 300 + 9000 * np.exp(-(dd / 30.0) ** 2) * (20.0 / t_code)
        rho = 1.2 + 0.2 * np.exp(-(dd / 30.0) ** 2)
        Y = np.exp(-(dd / 35.0) ** 2)
        prs = tab.p_of(rho * units["rho"], T, Y) / units["prs"]
        zero = np.zeros_like(rho)
        np.concatenate([a.ravel() for a in (rho, zero, zero, prs, Y)]).astype("<f8").tofile(d / f"data.{n:04d}.dbl")
        lines.append(f"{n} {t_code:.6e} 1.0e-03 {n * 10} single_file little rho vx1 vx2 prs tr1\n")
    (d / "dbl.out").write_text("".join(lines))


def test_run_ti_end_to_end_on_synthetic_pluto_dir(tmp_path, tab):
    run = tmp_path / "run"
    run.mkdir()
    units = run_ti.code_units()
    _write_pluto(run, tab, units)
    out = tmp_path / "img"
    run_ti.main(["--run", str(run), "--tables", str(TABLES), "--times-ns", "10", "--out", str(out),
                 "--filters", "a", "--defocus", "low,baseline", "--um-per-px", "10.72"])
    z = np.load(out / "frames_a.npz")
    for k in ("thin", "sa", "sa_lines", "sa_continuum", "thin_blur_low", "sa_blur_baseline"):
        assert np.isfinite(z[k]).all(), k
    assert z["thin"].max() > 0 and z["sa"].max() > 0
    assert np.all(z["sa"] <= z["thin"] * (1 + 5e-3) + 1e-9 * z["thin"].max())
    assert str(z["gate_mode"][0]) == "exact"
    # EOS inverse recovers the written temperature
    g = run_ti.pluto.read_grid(run / "grid.out")
    _, rho, T, Y, used = run_ti.snapshot_fields(run, 0, g, units, tab)
    assert used == "eos"
    for name in ("metrics_a_sa_low.csv", "metrics_a_thin_baseline.csv", "quicklook_sa_low_log.png",
                 "quicklook_sa_baseline_8bit.png", "image_summary.json"):
        assert (out / name).exists(), name


def test_gate_bracket_late_times():
    """astra 1213-psTi-B item 2: samples 799, 800.5, 805, 810 ns with values 0, 1, 0, 0 -> 0.26667 over [800, 810]."""
    from lipsim.image.run_ti import gate_frames
    ts = np.array([799.0, 800.5, 805.0, 810.0]) * 1e-9
    st = [np.array([v]) for v in (0.0, 1.0, 0.0, 0.0)]
    f, mode = gate_frames(ts, st, 800e-9, 10e-9)
    assert mode == "exact"
    assert abs(float(f[0]) - 0.266667) < 1e-5


def test_cool_absorbing_annulus_reduces_sa():
    """astra 1213-psTi-B item 1: a hot core behind a cool absorbing annulus must be absorbed in the sa image."""
    import lipsim.image.forward_ti as fw
    tab = fw.TablesTi(TABLES)
    r_edges = np.linspace(0, 40e-6, 41)
    T = np.where(np.arange(40) < 10, 9000.0, 3500.0)[None, :]
    rho = np.where(np.arange(40) < 10, 0.5, 30.0)[None, :]
    Y = np.ones_like(rho)
    x = np.array([0.0])
    img = fw.band_image(r_edges, rho, T, Y, tab, (510.0, 12.0), x)
    assert img["sa"]["total"][0, 0] < img["thin"]["total"][0, 0]


def test_annulus_line_opacity_absorbs_core():
    """astra 1213-psTi-B2: the same hot core, with a cool absorbing Ti annulus vs with ambient air instead of it; the
    self-absorbed/thin ratio must drop when the annulus is present (foreground line absorption is not discarded)."""
    import lipsim.image.forward_ti as fw
    tab = fw.TablesTi(TABLES)
    r_edges = np.linspace(0, 40e-6, 41)
    core = np.arange(40) < 10
    x = np.array([0.0])
    ratios = []
    for annulus in (True, False):
        T = np.where(core, 9000.0, 3500.0 if annulus else 300.0)[None, :]
        rho = np.where(core, 0.5, 30.0 if annulus else 1.2)[None, :]
        Y = np.where(core, 1.0, 1.0 if annulus else 0.0)[None, :]
        img = fw.band_image(r_edges, rho, T, Y, tab, (510.0, 12.0), x)
        ratios.append(img["sa"]["total"][0, 0] / img["thin"]["total"][0, 0])
    assert ratios[0] < ratios[1]


def test_decay_time_flat_curve():
    from lipsim.pipeline import metrics as mt
    t = np.array([300, 310, 311, 312, 324, 331, 350], float)
    y = np.full_like(t, 11.0)
    res = mt.decay_time(t, y)
    assert all(np.isnan(v) for v in res)
