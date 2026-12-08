"""Triple deck (TD) against Navier-Stokes (NS) for section 4 of the paper: data loading, conversions and the summary
table (summary.csv) of every number quoted in sections 4.2-4.4. The figures are drawn by fig_td_ns_panels.py.

    python3 fig_td_ns.py DATA_DIR OUT_DIR          writes OUT_DIR/summary.csv

DATA_DIR holds case_matrix.csv, ns/<case>/<case>_S_wall_final.txt (hamr phase-S wall data: x [mm], |phat|, phase,
p_mean [rho_inf U_inf^2], Cf_mean, ...) and td/<case>/results_surf.dat (x_TD, tau_TD, p_TD).
Conversions (paper, eqs. 2.27, 2.28 with beta, 2.38e):
    x_TD = (x - x_c) / u,  u = triple-deck length (case_matrix td_unit_mm), x_c = 100 mm
    TD:  p/p_inf - 1 = gamma lam^1/2 M Re0^-1/4 p_TD = 0.1319 p_TD,  tau / tau_undisturbed = tau_TD
    NS:  dp/p_inf = (p - p_ref) gamma M^2,  tau/tau_ref = Cf/Cf_ref  (ref: same radius and wall, no corner)
"""
import csv, math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

G, M = 1.4, 5.92
LAM, RE0 = 0.72164, 6.04e7 * (1 / ((G - 1) * M ** 2)) ** 0.76
PF = G * LAM ** 0.5 * M * RE0 ** -0.25            # 0.1319
XC = 100.0
BETA = 5.84                                       # (M^2-1)^1/2 as used for the TD radii
C2 = ((G + 1) * M ** 4 - 4 * M ** 2 + 4) / (4 * (M * M - 1) ** 1.5)   # Busemann second-order coefficient, 3.54
D0, LSCR = 0.25078, -0.16308
# ordered sequence, dark blue -> dark red (no yellow or light colours; Reviewer 1)
SEQ = ['#1f3d99', '#138086', '#4d7a12', '#c25e10', '#b2182b']


def seq(n):
    idx = np.linspace(0, len(SEQ) - 1, n)
    out = []
    for t in idx:
        i = min(int(t), len(SEQ) - 2); w = t - i
        a = np.array(matplotlib.colors.to_rgb(SEQ[i])); b = np.array(matplotlib.colors.to_rgb(SEQ[i + 1]))
        out.append(tuple((1 - w) * a + w * b))
    return out


def load(data):
    rows = {r['case']: r for r in csv.DictReader(open(os.path.join(data, 'case_matrix.csv')))}

    def case(c):
        r = rows[c]; u = float(r['td_unit_mm'])
        rad, wall = c.split('_')[-2], c.split('_')[-1]; ref = 'hre_ref_%s_%s' % (rad, wall)
        d = np.loadtxt(os.path.join(data, 'ns', c, c + '_S_wall_final.txt'))
        f = np.loadtxt(os.path.join(data, 'ns', ref, ref + '_S_wall_final.txt'))
        x = d[:, 0]
        dp = (d[:, 3] - np.interp(x, f[:, 0], f[:, 3])) * G * M * M
        tau = d[:, 4] / np.interp(x, f[:, 0], f[:, 4])
        T = np.loadtxt(os.path.join(data, 'td', c, 'results_surf.dat'), usecols=(0, 1, 2))
        th = float(r['theta_deg']); R = r['R']
        S = float(r['S'])
        return dict(case=c, u=u, X=(x - XC) / u, dp=dp, tau=tau, Xt=T[:, 0], taut=T[:, 1], pt=PF * T[:, 2],
                    alpha=float(r['alpha']), theta=th, Rtd=(math.inf if R == 'inf' else BETA * float(R)),
                    r_mm=r['r_body_mm'], Tw=float(r['Tw_K']), SL=float(r['SL']), S=S,
                    status=open(os.path.join(data, 'ns', c, 'RESULT')).read().strip())
    return case


def zeros(x, y):
    s = np.where(np.diff(np.sign(y)) != 0)[0]
    return [x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i]) for i in s]


def sweep_rows(case, kind):
    if kind == 'comp':
        return [('angle', [(case('hre_comp_a%d_r2p90mm_Tad' % a), r'$\alpha=%d$ (%.1f$\degree$)' % (a, a * 0.9118)) for a in (1, 2, 3, 4)],
                 r'$R=11.7$, adiabatic wall'),
                ('radius', [(case(c), lab) for c, lab in (('hre_comp_a3_r1p45mm_Tad', r'$R=5.8$'), ('hre_comp_a3_r2p90mm_Tad', r'$R=11.7$'),
                                                           ('hre_comp_a3_r5p80mm_Tad', r'$R=23.4$'), ('hre_comp_a3_r14p50mm_Tad', r'$R=58.4$'),
                                                           ('hre_comp_a3_planar_Tad', 'planar'))],
                 r'$\alpha=3$, adiabatic wall'),
                ('cooling', [(case(c), lab) for c, lab in (('hre_comp_a3_r2p90mm_Tad', r'$T_w^*=338$ K'), ('hre_comp_a3_r2p90mm_Thalf', '169 K'),
                                                           ('hre_comp_a3_r2p90mm_T2', '97 K'), ('hre_comp_a3_r2p90mm_T1', '49 K'))],
                 r'$\alpha=3$, $r^*=2.9$ mm')]
    return [('angle', [(case('hre_exp_am%d_r5p80mm_Tad' % a), r'$\alpha=-%d$ ($-$%.1f$\degree$)' % (a, a * 0.9118)) for a in (1, 2, 3, 4)],
             r'$R=23.4$, adiabatic wall'),
            ('radius', [(case(c), lab) for c, lab in (('hre_exp_am3_r5p80mm_Tad', r'$R=23.4$'), ('hre_exp_am3_r8p70mm_Tad', r'$R=35.0$'),
                                                       ('hre_exp_am3_r11p60mm_Tad', r'$R=46.7$'), ('hre_exp_am3_r14p50mm_Tad', r'$R=58.4$'))],
             r'$\alpha=-3$, adiabatic wall'),
            ('cooling', [(case(c), lab) for c, lab in (('hre_exp_am3_r5p80mm_Tad', r'$T_w^*=338$ K'), ('hre_exp_am3_r5p80mm_Thalf', '169 K'),
                                                       ('hre_exp_am3_r5p80mm_T2', '97 K'), ('hre_exp_am3_r5p80mm_T1', '49 K'))],
             r'$\alpha=-3$, $r^*=5.8$ mm')]


def sweep_figure(case, kind, out, xlim=(-12, 15), every=0.8):
    rows = sweep_rows(case, kind)
    fig, axs = plt.subplots(3, 2, figsize=(5.3, 7.4), sharex=True)
    letters = 'abcdef'
    for i, (name, items, fixed) in enumerate(rows):
        cols = seq(len(items))
        for (d, lab), col in zip(items, cols):
            k = np.unique(np.searchsorted(d['X'], np.arange(xlim[0], xlim[1] + 1e-9, every)))
            k = k[k < len(d['X'])]
            for j, (yt, yn) in enumerate(((d['pt'], d['dp']), (d['taut'], d['tau']))):
                ax = axs[i, j]
                w = (d['Xt'] >= xlim[0] - 1) & (d['Xt'] <= xlim[1] + 1)
                ax.plot(d['Xt'][w], yt[w], '-', color=col, lw=1.2, label=lab if j == 0 else None)
                ax.plot(d['X'][k], yn[k], 'o', ms=2.6, mfc='none', mec=col, mew=0.8)
        axs[i, 0].set_ylabel(r'$\Delta p/p_\infty$')
        axs[i, 1].set_ylabel(r'$\tau_w/\tau_{w,0}$')
        axs[i, 1].axhline(0 if kind == 'comp' else 1, color='0.6', lw=0.6, zorder=0)
        leg = axs[i, 0].legend(loc='lower left', bbox_to_anchor=(-0.02, 1.0), ncol=2 if len(items) <= 4 else 3, handlelength=1.2,
                               columnspacing=0.9, handletextpad=0.4, borderaxespad=0.1, title=fixed + ':',
                               alignment='left', title_fontsize=plt.rcParams['legend.fontsize'])
        for j in range(2):
            ax = axs[i, j]; ax.set_xlim(*xlim)
            ax.text(-0.27 if j == 0 else -0.24, 1.02, letters[2 * i + j], transform=ax.transAxes, fontweight='bold',
                    fontsize=plt.rcParams['font.size'] + 1, va='bottom')
    for j in range(2):
        axs[2, j].set_xlabel('triple-deck $x$')
    # key for line/marker meaning, beside the first row's legend
    axs[0, 1].plot([], [], '-', color='0.2', lw=1.2, label='triple deck')
    axs[0, 1].plot([], [], 'o', ms=2.6, mfc='none', mec='0.2', mew=0.8, label='Navier--Stokes')
    axs[0, 1].legend(loc='lower right', bbox_to_anchor=(1.02, 1.0), ncol=1, handlelength=1.4, borderaxespad=0.1)
    fig.tight_layout(h_pad=1.6, w_pad=1.2)
    fig.savefig(out)
    return fig


def summary(case, out_pdf, out_csv):
    cases = ['hre_comp_a1_r2p90mm_Tad', 'hre_comp_a2_r2p90mm_Tad', 'hre_comp_a3_r2p90mm_Tad', 'hre_comp_a4_r2p90mm_Tad',
             'hre_comp_a3_r1p45mm_Tad', 'hre_comp_a3_r5p80mm_Tad', 'hre_comp_a3_r14p50mm_Tad', 'hre_comp_a3_planar_Tad',
             'hre_comp_a3_r2p90mm_Thalf', 'hre_comp_a3_r2p90mm_T2', 'hre_comp_a3_r2p90mm_T1',
             'hre_exp_am1_r5p80mm_Tad', 'hre_exp_am2_r5p80mm_Tad', 'hre_exp_am3_r5p80mm_Tad', 'hre_exp_am4_r5p80mm_Tad',
             'hre_exp_am3_r8p70mm_Tad', 'hre_exp_am3_r11p60mm_Tad', 'hre_exp_am3_r14p50mm_Tad',
             'hre_exp_am3_r5p80mm_Thalf', 'hre_exp_am3_r5p80mm_T2', 'hre_exp_am3_r5p80mm_T1']
    res = []
    for c in cases:
        d = case(c); w = (d['X'] > -15) & (d['X'] < 20)
        pt = np.interp(d['X'], d['Xt'], d['pt']); tt = np.interp(d['X'], d['Xt'], d['taut'])
        ext = np.max if d['theta'] > 0 else np.min
        zt, zn = zeros(d['X'][w], tt[w]), zeros(d['X'][w], d['tau'][w])
        Lt = zt[-1] - zt[0] if len(zt) >= 2 else float('nan'); Ln = zn[-1] - zn[0] if len(zn) >= 2 else float('nan')
        res.append(dict(case=c, alpha=d['alpha'], theta_deg=d['theta'], R_TD=d['Rtd'], r_mm=d['r_mm'], Tw_K=d['Tw'], SL=d['SL'],
                        S_delta0_over_M=d['S'] * D0 / M, S_delta0_over_R=d['S'] * D0 / d['Rtd'],
                        dp_ext_TD=ext(pt[w]), dp_ext_NS=ext(d['dp'][w]), ratio=ext(d['dp'][w]) / ext(pt[w]),
                        busemann=1 + C2 * math.radians(d['theta']),
                        sep_TD=zt[0] if zt else '', reatt_TD=zt[-1] if zt else '', sep_NS=zn[0] if zn else '',
                        reatt_NS=zn[-1] if zn else '', L_TD=Lt, L_NS=Ln, L_NS_mm=Ln * d['u'], tau_ext_TD=(tt[w].min() if d['theta'] > 0 else tt[w].max()),
                        tau_ext_NS=(d['tau'][w].min() if d['theta'] > 0 else d['tau'][w].max()), NS_status=d['status']))
    with open(out_csv, 'w', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=list(res[0]), lineterminator='\n'); wr.writeheader()
        for r in res: wr.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})
    if out_pdf is None:
        return None, res
    fig, axs = plt.subplots(1, 2, figsize=(5.3, 2.3))
    th = np.linspace(-4.0, 4.0, 50)
    axs[0].plot(th, 1 + C2 * np.radians(th), '-', color='0.35', lw=1.0, label=r'$1+c_2\theta$ (Busemann)')
    groups = [('angle', 'k', 'o'), ('radius', SEQ[0], 's'), ('cooling', SEQ[4], '^')]
    def group(c):
        if c.endswith('_Tad') and ('r2p90' in c and 'comp' in c or 'r5p80' in c and 'exp' in c): return 'angle'
        if c.endswith('_Tad'): return 'radius'
        return 'cooling'
    done = set()
    for r in res:
        g = group(r['case']); col, mk = {k: (cc, m) for k, cc, m in groups}[g]
        lab = {'angle': 'angle sweep', 'radius': 'radius sweep', 'cooling': 'cooling sweep'}[g] if g not in done else None
        done.add(g)
        axs[0].plot(r['theta_deg'], r['ratio'], mk, ms=4, mfc='none' if r['theta_deg'] < 0 else col, mec=col, mew=0.9, label=lab)
    axs[0].set_xlabel(r'corner angle $\theta$ ($\degree$)'); axs[0].set_ylabel(r'$\Delta p_{\rm NS}/\Delta p_{\rm TD}$ at extremum')
    axs[0].axhline(1, color='0.75', lw=0.6, zorder=0)
    axs[0].legend(loc='upper left', bbox_to_anchor=(0.0, 1.02), handlelength=1.3, borderaxespad=0.2, labelspacing=0.25)
    sep = [r for r in res if isinstance(r['L_TD'], float) and not math.isnan(r['L_TD'])]
    for r in sep:
        g = group(r['case']); col, mk = {k: (cc, m) for k, cc, m in groups}[g]
        axs[1].plot(r['S_delta0_over_M'], r['L_NS'] / r['L_TD'], mk, ms=4, mfc=col, mec=col)
    axs[1].set_xlabel(r'$S\delta_0/M_\infty$'); axs[1].set_ylabel(r'separation length $L_{\rm NS}/L_{\rm TD}$')
    axs[1].axhline(1, color='0.75', lw=0.6, zorder=0)
    axs[1].set_ylim(0.9, 2.0); axs[1].set_xlim(0, 0.45)
    for ax, l in zip(axs, 'ab'):
        ax.text(-0.30, 1.03, l, transform=ax.transAxes, fontweight='bold', fontsize=plt.rcParams['font.size'] + 1, va='bottom')
        ax.margins(0.05)
    fig.tight_layout(w_pad=1.5)
    fig.savefig(out_pdf)
    return fig, res


if __name__ == '__main__':
    data, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
    rc = {'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 7.5,
          'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.frameon': False, 'axes.spines.top': False,
          'axes.spines.right': False, 'axes.titlelocation': 'left', 'pdf.fonttype': 42,
          'savefig.bbox': 'tight', 'savefig.dpi': 400, 'mathtext.fontset': 'cm', 'font.family': 'serif'}
    # matplotlib < 3.4 does not know 'axes.titlelocation'; keep only the keys this version supports
    plt.rcParams.update({k: v for k, v in rc.items() if k in plt.rcParams})
    case = load(data)
    summary(case, None, os.path.join(out, 'summary.csv'))
