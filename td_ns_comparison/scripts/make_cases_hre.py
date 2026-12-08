"""hamr2d decks for case 49 at the free stream of case 58 (Dong & Zhao 2021 / case 38): M = 5.92, T_inf = 48.69 K,
Re_L = 6.04e7 with L* = the corner station (100 mm here). Revision 2 of the axisymmetric-corner paper.

Why this free stream (revision2/ns_conditions_hre/NS_CONDITIONS_HRE.md): the small parameters of the cold-wall triple
deck are small there (chi = 0.012, 0.91 deg per unit of alpha, delta99 = 0.15 triple-deck units at the corner,
Re0^-1/8 = 0.14), whereas at the paper's free stream (Re_L = 1.08e5) chi = 0.30 and alpha = 4 is 17.8 deg.

Design for fast steady solutions:
  * attached or slightly separated corners (alpha = 1 ... 4, theta = 0.9 ... 3.6 deg; expansion -3.6 ... -10.9 deg);
  * NO leading edge: at Re_L = 6e7 the induced pressure at the corner is < 1 % of p_inf (weak interaction,
    chi_bar = M^3 sqrt(C) / sqrt(Re_x) ~ 0.02), so a similarity inflow profile 20 triple-deck units upstream is exact
    enough and the domain is only ~45 units long;
  * wall temperatures at or above T_inf (no thermal ramp needed), |SL| <= 1.6;
  * corner rounding matched to the triple deck (f = alpha/2 (x + sqrt(x^2 + rc^2)), rc = 0.5): hamr's softplus corner
    has the same corner slope for case.r_corner = 0.25 triple-deck units;
  * theta = 0 reference runs (same T_w and r*) give the undisturbed wall pressure and shear for the comparison.

Units: mm (x from the leading edge, which is outside the domain), U_inf, rho_inf, T_inf; Re = 6.04e5 per mm.
Power-law viscosity n = 0.76 (gas.Tsuth = -1), Pr = 0.72, as in the triple deck (case 58's IBL used Sutherland).

Usage (laptop, needs numpy + scipy):  python3 make_cases_hre.py ../../haar3d/tools/similarity.py .
"""
import csv, math, os, subprocess, sys

gam, n, Pr = 1.4, 0.76, 0.72
Minf, Tinf, Lstar_mm, ReL = 5.92, 48.69, 100.0, 6.04e7
lam, delta0, Lscr = 0.72164, 0.25078, -0.16308
hinf = 1 / ((gam - 1) * Minf ** 2)
Re0 = ReL * hinf ** n
Kfac = (gam - 1) ** -0.5 * lam ** 1.25 * Minf ** 0.5 * Re0 ** -0.125
Tr = 1 + math.sqrt(Pr) * (gam - 1) / 2 * Minf ** 2          # recovery temperature ratio (adiabatic wall) = 6.948
Re_mm = ReL / Lstar_mm
XC = Lstar_mm                                               # corner station


def SL_of(gw): return Kfac * gw ** (-(n + 0.5)) * Lscr
def S_of(gw): return Kfac * gw ** (-(n + 0.5))
def unit_mm(gw): return (gam - 1) ** 0.5 * lam ** -1.25 * Minf ** 1.5 * gw ** (n + 0.5) * Re0 ** -0.375 * Lstar_mm
def lowerdeck_mm(gw): return (gam - 1) ** 0.5 * lam ** -0.75 * Minf ** 1.5 * gw ** (n + 0.5) * Re0 ** -0.625 * Lstar_mm
def deg_per_alpha(): return math.degrees(lam ** 0.5 * Re0 ** -0.25)


# ------------------------------------------------------------------ case matrix
# Walls (T_w / T_inf): adiabatic recovery value, half of it (case 58's cooled wall), 2 and 1.
WALLS = {'Tad': Tr, 'Thalf': Tr / 2, 'T2': 2.0, 'T1': 1.0}
U_AD = unit_mm(Tr * hinf)                                   # 1.450 mm
R_BASE = 2.0 * U_AD                                         # r* = 2.900 mm: R = 2 on the adiabatic wall
R_EXP = 4.0 * U_AD                                          # r* = 5.800 mm: R = 4 on the adiabatic wall
CASES = []
def add(group, prio, alpha, r_mm, wall):                    # r_mm None = planar (hamr.axisym = 0, R = infinity)
    CASES.append(dict(group=group, priority=prio, alpha=alpha, r_mm=r_mm, wall=wall))
for a in (1.0, 2.0, 3.0, 4.0):                              # A: angle sweep, adiabatic wall, R = 2
    add('A-angle', 1, a, R_BASE, 'Tad')
for R in (1.0, 4.0, 10.0):                                  # B: radius sweep at alpha = 3, adiabatic (R = 2 is in A)
    add('B-radius', 1, 3.0, R * U_AD, 'Tad')
add('B-radius', 1, 3.0, None, 'Tad')
for a in (3.0,):                                            # C: cooling at fixed r* = 2.9 mm (R grows with cooling)
    for w in ('Thalf', 'T2', 'T1'):
        add('C-cooling', 1, a, R_BASE, w)
for a in (-4.0,):                                           # E: expansion (boat-tail), adiabatic, R = 4
    add('E-angle', 1, a, R_EXP, 'Tad')
for r in (R_BASE, R_EXP):                                   # REF: no corner, every wall, both radii
    for w in WALLS:
        add('REF', 1, 0.0, r, w)
for R in (1.0, 10.0):
    add('REF', 1, 0.0, R * U_AD, 'Tad')
add('REF', 1, 0.0, None, 'Tad')
for R in (6.0, 8.0):                                        # references for the expansion radius sweep (R = 10 is above)
    add('REF', 1, 0.0, R * U_AD, 'Tad')
# Small expansion angles (alpha = -8, -12 would give dp/p_inf < -1 from the linear upper deck); cooling and radius
# sweeps at alpha = -3.
for a in (-1.0, -2.0, -3.0):                                # E2: expansion angle sweep, adiabatic, R = 4
    add('E2-angle', 1, a, R_EXP, 'Tad')
for w in ('Thalf', 'T2', 'T1'):                             # E2: cooling at alpha = -3, r* = 5.8 mm
    add('E2-cooling', 1, -3.0, R_EXP, w)
for R in (6.0, 8.0, 10.0):                                  # E2: radius sweep at alpha = -3, adiabatic
    add('E2-radius', 1, -3.0, R * U_AD, 'Tad')


BETA_TD = 5.84                                              # (M^2-1)^1/2 = 5.835, rounded as in the laptop inputs of 2 Dec


def tag(x):
    s = ('%g' % abs(x)).replace('.', 'p')
    return ('m' if x < 0 else '') + s


def case_id(c):
    kind = 'ref' if c['alpha'] == 0 else ('comp' if c['alpha'] > 0 else 'exp')
    rp = 'planar' if c['r_mm'] is None else 'r%smm' % ('%.2f' % c['r_mm']).replace('.', 'p')
    ap = '' if c['alpha'] == 0 else '_a' + tag(c['alpha'])
    return 'hre_%s%s_%s_%s' % (kind, ap, rp, c['wall'])


def profile(sim, Tw_nd, x, out):
    r = subprocess.run([sys.executable, sim, str(Minf), str(Re_mm), str(x), str(n), str(Pr), '%.8f' % Tw_nd, out],
                       capture_output=True, text=True, check=True)
    hdr = [l for l in r.stdout.splitlines() if 'delta99' in l][0]
    return float(hdr.split('delta99=')[1].split()[0]), float(hdr.split('delta*=')[1].split()[0])


def beta_for(H, N, y1):
    lo, hi = 0.5, 20.0
    for _ in range(100):
        b = 0.5 * (lo + hi)
        if H * math.sinh(b / N) / math.sinh(b) > y1: lo = b
        else: hi = b
    return 0.5 * (lo + hi)


def r8(v, m=8): return int(m * math.ceil(v / m))


UP_UNITS, DOWN_UNITS = 20.0, 25.0     # domain extent in triple-deck units of the case's wall
BASE_PER_UNIT, FINE_PER_UNIT = 16, 32


def build(c, sim, outdir, cache):
    cid = case_id(c)
    twr = WALLS[c['wall']]; gw = twr * hinf; Tw = twr * Tinf
    u = unit_mm(gw); lo = lowerdeck_mm(gw)
    planar = c['r_mm'] is None
    r_b = 1000.0 if planar else c['r_mm']
    R = math.inf if planar else BETA_TD * r_b / u    # paper (2.27): R = beta r*/(triple-deck unit), beta = (M^2-1)^1/2
    th = c['alpha'] * deg_per_alpha(); tr = math.radians(th); comp = th >= 0
    if twr not in cache: cache[twr] = profile(sim, twr, XC, os.path.join(outdir, '_tmp.dat'))
    d99c, dstc = cache[twr]
    d99 = lambda x: d99c * math.sqrt(x / XC)
    x_in = XC - UP_UNITS * u
    l_f = DOWN_UNITS * u
    if th < 0 and not planar: l_f = min(l_f, 0.8 * r_b / math.sin(-tr))
    x_out = XC + l_f * math.cos(tr)
    y_end = l_f * math.sin(tr)
    H = max(8 * d99(x_out), 4 * u) + (1.35 * y_end if comp else 0.0)
    H = float('%.3g' % H)
    y1 = lo / 12.0                                   # 12 cells across the lower deck (NS_CONVERGENCE_PRELIM.md 2; as run since 2 Dec)
    dx0 = u / BASE_PER_UNIT
    Nx = r8((x_out - x_in) / dx0); Ny = 256
    b = beta_for(H, Ny, y1)
    if b > 7.0: Ny = 384; b = beta_for(H, Ny, y1)
    if b > 7.0: Ny = 512; b = beta_for(H, Ny, y1)
    box = (XC - 4 * u, -0.5 * u if th < 0 else -0.05 * u,
           XC + 8 * u * math.cos(tr), max(2.5 * d99(XC), 2 * u) + max(0.0, 8 * u * math.sin(tr)))
    pname = 'prof_hre_Tw%s_x%s.dat' % (('%.3f' % twr).replace('.', 'p'), ('%.3f' % x_in).replace('.', 'p'))
    pdir = os.path.join(outdir, 'profiles'); os.makedirs(pdir, exist_ok=True)
    if not os.path.exists(os.path.join(pdir, pname)):
        profile(sim, twr, x_in, os.path.join(pdir, pname))
    d99_in = d99(x_in)
    rec = dict(case=cid, group=c['group'], priority=c['priority'], alpha=c['alpha'], theta_deg=round(th, 4),
               R=('inf' if planar else round(R, 3)), SL=round(SL_of(gw), 4), S=round(S_of(gw), 3), g_w=round(gw, 5),
               Tw_K=round(Tw, 2), Tw_over_Tinf=round(twr, 5), r_body_mm=('planar' if planar else round(r_b, 4)),
               td_unit_mm=round(u, 5), lower_deck_mm=round(lo, 6), delta99_corner_mm=round(d99c, 5),
               d99_over_unit=round(d99c / u, 3), d99_over_r=(0 if planar else round(d99c / r_b, 4)),
               M_theta=round(Minf * abs(tr), 3), r_corner_mm=round(0.25 * u, 5),
               x_in_mm=round(x_in, 4), x_out_mm=round(x_out, 4), H_mm=H, Nx=Nx, Ny=Ny, beta_y=round(b, 4),
               y1_mm=float('%.3g' % y1), dx_finest_mm=round(u / FINE_PER_UNIT, 6), profile=pname,
               U_duration=round(6 * (x_out - x_in), 1), U_stats_after=round(1.5 * (x_out - x_in), 1))
    cdir = os.path.join(outdir, 'cases', cid); os.makedirs(cdir, exist_ok=True)
    write_inputs(rec, cdir, box, planar)
    return rec


def write_inputs(r, cdir, box, planar):
    cid = r['case']
    kind = 'reference (no corner)' if r['alpha'] == 0 else ('compression corner' if r['alpha'] > 0 else 'expansion corner')
    head = f"""# {cid}: {kind}, {'planar' if planar else 'circular cylinder (axisymmetric)'}, laminar
# alpha = {r['alpha']} (theta = {r['theta_deg']} deg), R = {r['R']} (r_body = {r['r_body_mm']} mm), SL = {r['SL']} (S = {r['S']}),
# T_w = {r['Tw_K']} K = {r['Tw_over_Tinf']} T_inf. Triple-deck inputs: alpha, R, SL above.
# Free stream of case 58 (Dong & Zhao 2021): M = 5.92, T_inf = 48.69 K, Re_L = 6.04e7 at the corner (L* = 100 mm);
# mu ~ T^0.76, Pr = 0.72. Units: mm (x from the leading edge), U_inf, rho_inf, T_inf; Re = 6.04e5 per mm.
# Triple-deck unit {r['td_unit_mm']} mm, lower deck {r['lower_deck_mm']} mm, flat-plate delta99 at the corner {r['delta99_corner_mm']} mm.
# No leading edge in the domain: similarity inflow profile at x = {r['x_in_mm']} mm (20 triple-deck units upstream).
# Generated by make_cases_hre.py; regenerate rather than edit by hand.
"""
    x0, y0, x1, y1 = box
    common = f"""# --- grid: xi = x of the wall point (cylinder then frustum), eta in [0, 1] (sinh stretching to H, first cell {r['y1_mm']} mm)
geometry.coord_sys = 0
geometry.prob_lo = {r['x_in_mm']} 0.0
geometry.prob_hi = {r['x_out_mm']} 1.0
geometry.is_periodic = 0 0
amr.n_cell = {r['Nx']} {r['Ny']}
amr.blocking_factor_x = 8
amr.blocking_factor_y = 8
amr.max_grid_size_x = 64
amr.max_grid_size_y = 64
DistributionMapping.strategy = SFC
# --- adaptivity: base dx = unit/16; corner box and shocks/shear layers refined once (x only) to unit/32
amr.max_level = 1
amr.ref_ratio_vect = 2 1
hamr.tag_maxlev = 1
amr.regrid_int = 4
amr.n_error_buf = 4
amr.grid_eff = 0.7
hamr.tag_eps = 2e-3
hamr.tag_phi = 1
hamr.refine_box_lo_0 = {x0:.5f} {y0:.5f}
hamr.refine_box_hi_0 = {x1:.5f} {y1:.5f}
# --- scheme (paper defaults)
hamr.ducros = 0
hamr.wall_ghost = 2
hamr.eps_n = 1e-4
hamr.visc_narrow = 1
# --- flow
gas.Mach = 5.92
gas.Re = {Re_mm:.1f}
gas.Pr = 0.72
gas.Tsuth = -1
gas.omega = 0.76
gas.viscous = 1
case.name = axicorner
hamr.axisym = {0 if planar else 1}{'                       # planar ramp (R = infinity)' if planar else '                       # r = r_body + y'}
case.r_body = {r['r_body_mm'] if not planar else 1000.0}
case.x_corner = {XC}
case.theta_deg = {r['theta_deg']}          # + flare, - boat-tail
case.r_corner = {r['r_corner_mm']}          # 0.25 triple-deck units: same corner slope as the triple deck's rc = 0.5
case.profile = {r['profile']}
case.x0 = {r['x_in_mm']}
case.x1 = {r['x_out_mm']}
case.H = {r['H_mm']}
case.beta_y = {r['beta_y']}
case.Twall = {r['Tw_over_Tinf']}
case.vcut_y = {3 * math.sqrt(r['x_in_mm'] / XC) * r['delta99_corner_mm']:.5f}
case.vcut_width = {0.5 * math.sqrt(r['x_in_mm'] / XC) * r['delta99_corner_mm']:.5f}
bc.lo = inflow wall_iso
bc.hi = outflow farfield
bc.fallback_hi = outflow outflow
"""
    cfl_S = 0.2 if r['alpha'] == 0 else 0.4                 # as run since 2 Dec: references 0.2, corners 0.4
    S = f"""{head}# PHASE S: steady solution by local pseudo-time stepping (60 000 steps; run_case compares wall passes 30 000 apart)
max_step = 60000
stop_time = 1e9
amr.checkpoint_files_output = 1
amr.check_int = 10000
amr.check_file = chk
amr.plot_files_output = 1
amr.plot_int = 50000
amr.plot_file = plt
hamr.diag_every = 200
hamr.diag_file = {cid}_S_diag.txt
hamr.dump = {cid}_S
amr.v = 1
hamr.local_dt = 1
hamr.cfl = {cfl_S}
hamr.cfl_visc = {cfl_S}
{common}"""
    U = f"""{head}# run_case: U_duration={r['U_duration']} U_stats_after={r['U_stats_after']}
# PHASE U: time-accurate continuation, only if phase S is not steady (6 flow-through times of the domain).
max_step = 100000000
stop_time = {r['U_duration']}
amr.checkpoint_files_output = 1
amr.check_int = 5000
amr.check_file = chkU
amr.plot_files_output = 1
amr.plot_int = -1
amr.plot_per = {round((r['x_out_mm'] - r['x_in_mm']) / 50, 4)}
amr.plot_file = pltU
amr.plot_vars = ALL
hamr.diag_every = 100
hamr.diag_file = {cid}_U_diag.txt
hamr.wall_file = {cid}_U_wall.txt
hamr.wall_every = 2000
stat.t0 = {r['U_stats_after']}
amr.v = 1
hamr.local_dt = 0
hamr.cfl = 0.5
hamr.cfl_visc = 0.4
{common}"""
    open(os.path.join(cdir, cid + '_S.in'), 'w').write(S)
    open(os.path.join(cdir, cid + '_U.in'), 'w').write(U)


def td_input(r, tddir):
    """Triple-deck deck (cpp/src/triple-deck.cpp of case 49) for the corner cases."""
    if r['alpha'] == 0: return
    d = os.path.join(tddir, r['case']); os.makedirs(d, exist_ok=True)
    radius = 1.0e4 if r['R'] == 'inf' else float('%g' % r['R'])    # already beta r*/unit, as in (2.27)
    open(os.path.join(d, 'input.inp'), 'w').write(f"""# {r['case']}: triple deck matching the hamr case of the same name
# theta = {r['theta_deg']} deg, r* = {r['r_body_mm']} mm, T_w = {r['Tw_K']} K; M = 5.92, T_inf = 48.69 K, Re_L = 6.04e7
# {'planar case: radius 1e4 stands for R = infinity' if r['R'] == 'inf' else 'scaled radius R = beta r*/(triple-deck unit), beta = sqrt(M^2-1) = 5.84 (2 Dec 2026)'}
tol 5.0e-4
dt 0.002
max_iter 1000000000
alpha {r['alpha']}
R 0.5
radius {radius}
SL {r['SL']}
imax 401
jmax 51
A 10.0
B 10.0
ymax 16
surface_file results_surf.dat
tecplot_file results.tec
""")


def main():
    sim, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    tddir = sys.argv[3] if len(sys.argv) > 3 else os.path.join(outdir, 'td_inputs')
    cache, rows = {}, []
    for c in CASES:
        rows.append(build(c, sim, outdir, cache))
    tmp = os.path.join(outdir, '_tmp.dat')
    if os.path.exists(tmp): os.remove(tmp)
    with open(os.path.join(outdir, 'case_matrix.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n'); w.writeheader(); w.writerows(rows)
    for r in rows: td_input(r, tddir)
    os.makedirs(os.path.join(outdir, 'lists'), exist_ok=True)
    new = [r['case'] for r in rows if r['group'] == 'E-radius' or (r['group'] == 'REF' and r['r_body_mm'] in (round(6 * U_AD, 4), round(8 * U_AD, 4)))]
    open(os.path.join(outdir, 'lists', 'expansion_radius.txt'), 'w').write(
        '# added 1 Dec 2026: expansion radius sweep (alpha = -12, R = 6, 8, 10) and its references; run after priority 1\n'
        + '\n'.join([i for i in new if '_ref_' in i] + [i for i in new if '_ref_' not in i]) + '\n')
    for p in (1, 2):
        ids = [r['case'] for r in rows if r['priority'] == p]
        if p == 1:   # references first (fastest), then corners
            ids = [i for i in ids if '_ref_' in i] + [i for i in ids if '_ref_' not in i]
        open(os.path.join(outdir, 'lists', 'priority%d.txt' % p), 'w').write('\n'.join(ids) + '\n')
    print('Re0 = %.4g, chi = %.4f, %.4f deg per unit alpha, adiabatic T_w = %.1f K, unit(ad) = %.4f mm'
          % (Re0, Minf ** 2 * Re0 ** -0.5, deg_per_alpha(), Tr * Tinf, U_AD))
    for r in rows:
        print('%-36s th=%7.3f R=%7s SL=%7.3f u=%7.4f x=[%8.3f,%8.3f] H=%6.3g N=%4dx%3d b=%.2f y1=%.2e'
              % (r['case'], r['theta_deg'], r['R'], r['SL'], r['td_unit_mm'], r['x_in_mm'], r['x_out_mm'], r['H_mm'],
                 r['Nx'], r['Ny'], r['beta_y'], r['y1_mm']))


if __name__ == '__main__':
    main()
