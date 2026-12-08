# Copy of HWM_Adaptive_JCP/haar3d/tools/similarity.py (the profile generator of the hamr decks), kept here so that
# the numbers of revision 2 can be recomputed from this folder alone. Do not edit; update from the original.
"""Compressible laminar flat-plate boundary layer (similarity solution).

Howarth-Dorodnitsyn variable eta = sqrt(Re/(2x)) * int_0^y rho dy  (rho_inf = u_inf = T_inf = 1,
lengths in units of the reference length, Re = rho_inf u_inf L / mu_inf), constant pressure,
ideal gas with constant cp, viscosity mu = T^omega (C = rho mu = T^(omega-1)):
    (C f'')' + f f'' = 0
    (C g')' + Pr f g' + Pr (gamma-1) M^2 C f''^2 = 0,     g = T
f(0) = f'(0) = 0, f'(inf) = 1; g(inf) = 1; g(0) = Tw (isothermal) or g'(0) = 0 (adiabatic).

Usage: python similarity.py M Re x0 [omega] [Pr] [Tw|adiabatic] out.dat
Writes y rho u v w T at station x0 (v from d(psi)/dx by finite differences) and prints
Cf*sqrt(Re_x), wall temperature, displacement and boundary-layer thicknesses.
"""
import sys, numpy as np
try:
    from scipy.integrate import solve_bvp, cumulative_trapezoid
except ImportError:                                    # scipy < 1.6 calls it cumtrapz and has no 'initial'
    from scipy.integrate import solve_bvp, cumtrapz

    def cumulative_trapezoid(y, x, initial=0.0):
        return np.concatenate(([initial], cumtrapz(y, x)))

if not hasattr(np, 'trapezoid'):                       # numpy < 2.0 still calls it trapz
    np.trapezoid = np.trapz

def solve(M, omega=0.76, Pr=0.72, gam=1.4, Tw=None, etamax=14.0, n=4001, Ts=None):
    """omega: power-law exponent; Ts > 0: Sutherland constant S/T_inf (then omega is ignored)."""
    def mu(g): return g ** 1.5 * (1 + Ts) / (g + Ts) if Ts else g ** omega
    def C(g): g = np.maximum(g, 1e-6); return mu(g) / g
    def rhs(eta, Y):
        f, fp, s, g, q = Y            # s = C f'', q = C g'
        g = np.maximum(g, 1e-6)
        fpp = s / C(g); gp = q / C(g)
        return np.vstack([fp, fpp, -f * fpp, gp, -Pr * f * gp - Pr * (gam - 1) * M ** 2 * C(g) * fpp ** 2])
    def bc(a, b):
        r = [a[0], a[1], b[1] - 1, b[3] - 1]
        r.append(a[4] if Tw is None else a[3] - Tw)
        return np.array(r)
    eta = np.linspace(0, etamax, 400)
    Tr = 1 + np.sqrt(Pr) * (gam - 1) / 2 * M ** 2
    g0 = (Tr if Tw is None else Tw) + (1 - (Tr if Tw is None else Tw)) * (1 - np.exp(-eta))
    Y0 = np.vstack([eta - 1 + np.exp(-eta), 1 - np.exp(-eta), 0.5 * np.exp(-eta), g0, -0.1 * np.exp(-eta)])
    sol = solve_bvp(rhs, bc, eta, Y0, tol=1e-9, max_nodes=200000)
    if not sol.success:
        raise RuntimeError(sol.message)
    e = np.linspace(0, etamax, n)
    return e, sol.sol(e)

def station(x, Re, e, Y):
    f, fp, s, g, q = Y
    yhat = cumulative_trapezoid(g, e, initial=0.0)           # int T d eta  (rho = 1/T)
    y = np.sqrt(2 * x / Re) * yhat
    return y, fp, g, f

if __name__ == '__main__':
    M, Re, x0 = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    omega = float(sys.argv[4]) if len(sys.argv) > 4 else 0.76
    Pr = float(sys.argv[5]) if len(sys.argv) > 5 else 0.72
    Tw = None if (len(sys.argv) <= 6 or sys.argv[6] == 'adiabatic') else float(sys.argv[6])
    out = sys.argv[7] if len(sys.argv) > 7 else 'profile.dat'
    Ts = float(sys.argv[8]) if len(sys.argv) > 8 else None
    e, Y = solve(M, omega, Pr, Tw=Tw, Ts=Ts)
    muw = Y[3, 0] ** 1.5 * (1 + Ts) / (Y[3, 0] + Ts) if Ts else Y[3, 0] ** omega
    y, u, T, f = station(x0, Re, e, Y)
    # v from rho v = -d psi/dx at fixed y, psi = sqrt(2 x / Re) f(eta(x, y))
    dx = 1e-4 * x0
    def psi_at(x, yy):
        yx, ux, Tx, fx = station(x, Re, e, Y)
        etax = np.interp(yy, yx, e, right=np.nan)
        fy = np.interp(etax, e, fx)
        big = np.isnan(etax)
        fy[big] = fx[-1] + (yy[big] - yx[-1]) / np.sqrt(2 * x / Re)   # freestream: f ~ eta + const
        return np.sqrt(2 * x / Re) * fy
    rhov = -(psi_at(x0 + dx, y) - psi_at(x0 - dx, y)) / (2 * dx)
    rho = 1 / T; v = rhov / rho
    Cw = muw / Y[3, 0]
    # Cf = 2 tau_w / (rho u^2), tau_w = mu_w du/dy|_w = mu_w * f''(0) * sqrt(Re/(2x)) * rho_w / Re
    fpp0 = Y[2, 0] / Cw
    cf_sqrtRex = np.sqrt(2) * Cw * fpp0
    d99 = y[np.argmax(u >= 0.99)]
    dstar = np.trapezoid(1 - rho * u, y)
    hdr = '# M=%g Re=%g x0=%g omega=%g Pr=%g Tw=%s  Tw_sol=%.6f  Cf*sqrt(Re_x)=%.6f  delta99=%.6e  delta*=%.6e\n# y rho u v w T' % (
        M, Re, x0, omega, Pr, 'adiabatic' if Tw is None else Tw, Y[3, 0], cf_sqrtRex, d99, dstar)
    np.savetxt(out, np.column_stack([y, rho, u, v, 0 * y, T]), header=hdr[2:], comments='# ')
    print(hdr)
