"""Figures 10-12 of the paper (section 4), one PDF per subfigure, and summary.csv.

    python3 fig_td_ns_panels.py DATA_DIR OUT_DIR

Uses the data loading, conversions and case lists of fig_td_ns.py (same folder). Writes
    comp_{angle,radius,cooling}_{p,tau}.pdf, exp_{angle,radius,cooling}_{p,tau}.pdf, summary_{ratio,length}.pdf
"""
import math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig_td_ns as F

W, H = 2.3, 1.75        # panel size (in), printed at about half the text width
RC = {'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7,
      'ytick.labelsize': 7, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False,
      'pdf.fonttype': 42, 'savefig.bbox': 'tight', 'savefig.dpi': 400, 'mathtext.fontset': 'cm', 'font.family': 'serif'}
KEY_LOC = {('comp', 'p'): 'upper left', ('comp', 'tau'): 'lower left', ('exp', 'p'): 'lower right', ('exp', 'tau'): 'upper right'}


def panel(items, kind, q, xlim, every=0.8, key=False):
    fig, ax = plt.subplots(figsize=(W, H))
    for (d, lab), col in zip(items, F.seq(len(items))):
        k = np.unique(np.searchsorted(d['X'], np.arange(xlim[0], xlim[1] + 1e-9, every))); k = k[k < len(d['X'])]
        yt, yn = (d['pt'], d['dp']) if q == 'p' else (d['taut'], d['tau'])
        w = (d['Xt'] >= xlim[0] - 1) & (d['Xt'] <= xlim[1] + 1)
        ax.plot(d['Xt'][w], yt[w], '-', color=col, lw=1.1, label=lab)
        ax.plot(d['X'][k], yn[k], 'o', ms=2.4, mfc='none', mec=col, mew=0.7)
    ax.set_xlim(*xlim); ax.set_xlabel('triple-deck $x$')
    if q == 'p':
        ax.set_ylabel(r'$\Delta p/p_\infty$')
        if kind == 'exp':      # free band below the curves for the legend
            lo, hi = ax.get_ylim(); ax.set_ylim(lo - 0.45 * (hi - lo), hi)
        ax.legend(loc=KEY_LOC[(kind, 'p')], handlelength=1.2, borderaxespad=0.2, labelspacing=0.2,
                  ncol=2 if kind == 'exp' else 1, columnspacing=0.8)
    else:
        ax.set_ylabel(r'$\tau_w/\tau_{w,0}$')
        ax.axhline(0 if kind == 'comp' else 1, color='0.6', lw=0.6, zorder=0)
        if key:
            if kind == 'comp':
                lo, hi = ax.get_ylim(); ax.set_ylim(lo - 0.3 * (hi - lo), hi)
            h1, = ax.plot([], [], '-', color='0.2', lw=1.1); h2, = ax.plot([], [], 'o', ms=2.4, mfc='none', mec='0.2', mew=0.7)
            ax.legend([h1, h2], ['triple deck', 'Navier--Stokes'], loc=KEY_LOC[(kind, 'tau')], handlelength=1.3, borderaxespad=0.2,
                      ncol=2 if kind == 'comp' else 1, columnspacing=0.8)
    return fig


def labels(kind):
    # legend labels without the fixed parameters (those are in the captions); physical angle alpha*
    if kind == 'comp':
        return {'angle': [r'$\alpha=%d$ ($%.1f\degree$)' % (a, a * 0.9118) for a in (1, 2, 3, 4)],
                'radius': [r'$R=5.8$', r'$R=11.7$', r'$R=23.4$', r'$R=58.4$', 'planar'],
                'cooling': ['338 K', '169 K', '97 K', '49 K']}
    return {'angle': [r'$\alpha=-%d$ ($-%.1f\degree$)' % (a, a * 0.9118) for a in (1, 2, 3, 4)],
            'radius': [r'$R=23.4$', r'$R=35.0$', r'$R=46.7$', r'$R=58.4$'],
            'cooling': ['338 K', '169 K', '97 K', '49 K']}


def summary_panels(case, out):
    import csv
    res = F.summary(case, None, os.path.join(out, 'summary.csv'))[1]
    groups = {'angle': ('k', 'o'), 'radius': (F.SEQ[0], 's'), 'cooling': (F.SEQ[4], '^')}
    def group(c):
        if c.endswith('_Tad') and ('r2p90' in c and 'comp' in c or 'r5p80' in c and 'exp' in c): return 'angle'
        return 'radius' if c.endswith('_Tad') else 'cooling'
    fig, ax = plt.subplots(figsize=(W, H))
    th = np.linspace(-4.0, 4.0, 50)
    ax.plot(th, 1 + F.C2 * np.radians(th), '-', color='0.35', lw=1.0, label=r'$1+c_2\alpha^*$')
    done = set()
    for r in res:
        g = group(r['case']); col, mk = groups[g]
        ax.plot(r['theta_deg'], r['ratio'], mk, ms=3.6, mfc='none' if r['theta_deg'] < 0 else col, mec=col, mew=0.8,
                label=None if g in done else g + ' sweep'); done.add(g)
    ax.axhline(1, color='0.75', lw=0.6, zorder=0)
    ax.set_xlabel(r'corner angle $\alpha^*$ ($\degree$)'); ax.set_ylabel(r'$\Delta p_{\rm NS}/\Delta p_{\rm TD}$')
    ax.legend(loc='upper left', handlelength=1.2, borderaxespad=0.2, labelspacing=0.2); ax.margins(0.05)
    fig.savefig(os.path.join(out, 'summary_ratio.pdf')); figs = [fig]
    fig, ax = plt.subplots(figsize=(W, H))
    for r in res:
        if isinstance(r['L_TD'], float) and not math.isnan(r['L_TD']):
            col, mk = groups[group(r['case'])]
            ax.plot(r['S_delta0_over_M'], r['L_NS'] / r['L_TD'], mk, ms=3.6, mfc=col, mec=col)
    ax.axhline(1, color='0.75', lw=0.6, zorder=0)
    ax.set_xlabel(r'$S\delta_0/M_\infty$'); ax.set_ylabel(r'$L_{\rm NS}/L_{\rm TD}$')
    ax.set_xlim(0, 0.45); ax.set_ylim(0.9, 2.0)
    fig.savefig(os.path.join(out, 'summary_length.pdf')); figs.append(fig)
    return figs


def main(data, out):
    os.makedirs(out, exist_ok=True); plt.rcParams.update(RC)
    case = F.load(data); figs = {}
    for kind, xlim in (('comp', (-12, 15)), ('exp', (-6, 15))):
        lab = labels(kind)
        for name, items, fixed in F.sweep_rows(case, kind):
            its = [(d, l) for (d, _), l in zip(items, lab[name])]
            for q in ('p', 'tau'):
                fig = panel(its, kind, q, xlim, key=(name == 'angle'))
                fn = os.path.join(out, '%s_%s_%s.pdf' % (kind, name, q)); fig.savefig(fn); figs[fn] = fig
    for fig, fn in zip(summary_panels(case, out), ('summary_ratio.pdf', 'summary_length.pdf')):
        figs[os.path.join(out, fn)] = fig
    return figs


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
