"""Section 2 and table 1 of the revision-2 paper: every parameter that follows from the free stream of
Dong & Zhao (2021, J. Fluid Mech. 913, A22), the free stream of the Navier-Stokes comparison of section 4.

    cd revision2/numbers ; python3 section2_parameters.py [--fresh]

--fresh recomputes the Keller-box constants (~8 min, tools/keller_box.py); otherwise numbers_cache.json.

Inputs (Dong & Zhao 2021, section 3): M = 5.92, T_inf = 48.69 K, Sutherland's law with C = 110.4 K, Pr = 0.72,
gamma = 1.4, adiabatic wall, R = U delta*/nu = Delta U L/nu = 131 820 at the station of interest (here the corner).
Chosen: L* = 0.1 m (the corner station; it only fixes the mm scale of section 4). Theory: power-law viscosity n = 0.76.

1. lambda, delta0, script-L and Mbar. They come from the main part of the boundary layer, eqs. (2.15)-(2.25),
   which contains only n, Pr and gamma: they do not depend on the free stream, and are the same as in revision 1.
2. Delta = delta*/(nu L/U)^1/2 of Dong & Zhao's adiabatic compressible Blasius profile (Sutherland), and from it
   Re_L = (R/Delta)^2; stagnation temperature; adiabatic wall temperature.
3. h_inf, g_w, Re0, chi, eps, Re0^-1/8, angle per unit alpha (2.27), pressure per unit p (2.38e), S and SL (2.17),
   the triple-deck length and the R estimates after (2.27), R = beta (R*/L*) L*/length, beta = (M^2-1)^1/2.
"""
import json, math, os, sys
import numpy as np
if not hasattr(np, 'trapezoid'):               # numpy < 2.0 still calls it trapz
    np.trapezoid = np.trapz

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'tools'))
import similarity as sim                       # copy of HWM_Adaptive_JCP/haar3d/tools/similarity.py

GAM, N, PR = 1.4, 0.76, 0.72                   # gas, power-law exponent of the theory, Prandtl number
M, TINF, CSUTH, R_DZ = 5.92, 48.69, 110.4, 131820.0      # Dong & Zhao (2021)
L_MM = 100.0                                   # L* = 0.1 m (corner station)
RGAS = 287.05
TW_DZ = 6.95                                   # Dong & Zhao's (nearly adiabatic) wall, T_w/T_inf


def keller_box(fresh):
    cache = os.path.join(HERE, 'numbers_cache.json')
    if not fresh and os.path.exists(cache):
        return json.load(open(cache))['kb']['800']
    import keller_box as kb
    return kb.constants(800)


def blasius(Tw=None):
    """Dong & Zhao's mean flow: compressible Blasius, Sutherland; Tw = T_w/T_inf (None: adiabatic). similarity.py uses
    the Howarth variable y = (2 nu x/U)^1/2 int T d eta, so delta* = (2 nu x/U)^1/2 int (T - f') d eta."""
    e, Y = sim.solve(M, Pr=PR, gam=GAM, Tw=Tw, Ts=CSUTH / TINF, etamax=20.0, n=20001)
    f, fp, s, g, q = Y
    return math.sqrt(2.0) * np.trapezoid(g - fp, e), g[0]


def main():
    fresh = '--fresh' in sys.argv
    kb = keller_box(fresh)
    lam, d0, Ls, Mb = kb['lam'], kb['delta0'], kb['Lscr'], kb['Mbar']
    print('1. Keller-box constants (N = 800; independent of the free stream)')
    print('   lambda = %.5f   delta0 = %.5f   script-L = %.5f   Mbar = %.5f' % (lam, d0, Ls, Mb))
    print('   check: Mbar = (1 + L/delta0)^-1/2 = %.5f' % (1 + Ls / d0) ** -0.5)
    lam, d0, Ls = 0.72164, 0.25078, -0.16308     # the printed values, used below (as in every other script)

    Delta_ad, Tad_DZ = blasius()
    Delta, _ = blasius(TW_DZ)                     # Dong & Zhao's wall: T_w = 6.95 T_inf
    ReL = (R_DZ / Delta) ** 2
    T0 = TINF * (1 + (GAM - 1) / 2 * M ** 2)
    rec = 1 + math.sqrt(PR) * (GAM - 1) / 2 * M ** 2
    print('\n2. Free stream (Dong & Zhao 2021)')
    print('   M = %.2f  T_inf = %.2f K  T_0 = T_inf (1 + (g-1)/2 M^2) = %.1f K' % (M, TINF, T0))
    print('   Delta = delta*/(nu L/U)^1/2 at T_w = 6.95 T_inf (Sutherland) = %.3f  (adiabatic: %.3f; Dong & Zhao: about 16.9)' % (Delta, Delta_ad))
    print('   Re_L = (R/Delta)^2 = %.5g   with R = %.0f' % (ReL, R_DZ))
    print('   adiabatic wall: T_w/T_inf = %.3f (Sutherland profile), %.3f (recovery factor Pr^1/2) -> %.1f K'
          % (Tad_DZ, rec, rec * TINF))
    ReL = 6.04e7                                  # printed value, used below
    a = math.sqrt(GAM * RGAS * TINF); U = M * a
    mu = 1.716e-5 * (TINF / 273.15) ** 1.5 * (273.15 + 110.4) / (TINF + 110.4)
    rho = ReL / (L_MM / 1000) * mu / U; p = rho * RGAS * TINF
    p0 = p * (T0 / TINF) ** (GAM / (GAM - 1))
    print('   implied by L* = 0.1 m (information only): U = %.0f m/s, Re/m = %.3g, rho = %.2f kg/m3, p_inf = %.1f kPa, p_0 = %.1f MPa'
          % (U, ReL / 0.1, rho, p / 1e3, p0 / 1e6))

    h = 1 / ((GAM - 1) * M ** 2)
    Re0 = ReL * h ** N
    chi = M ** 2 * Re0 ** -0.5
    print('\n3. Parameters of section 2')
    print('   h_inf = 1/((g-1)M^2) = %.5f   Re0 = Re_L h_inf^n = %.3g   chi = M^2 Re0^-1/2 = %.3f' % (h, Re0, chi))
    print('   eps = Re0^-1/4 = %.4f   Re0^-1/8 = %.3f' % (Re0 ** -0.25, Re0 ** -0.125))
    print('   angle per unit alpha (2.27) = %.3f deg   (p/p_inf - 1) per unit p (2.38e) = %.4f'
          % (math.degrees(lam ** 0.5 * Re0 ** -0.25), GAM * lam ** 0.5 * M * Re0 ** -0.25))
    print('   consistency limit |SL| << M |L|/delta0 = %.2f' % (M * abs(Ls) / d0))
    beta = math.sqrt(M * M - 1)
    print('   %-22s %8s %8s %8s %8s %10s %12s' % ('wall', 'T_w (K)', 'g_w', 'S', 'SL', 'length (mm)', 'R at R*/L*=1'))
    for name, twr in (('adiabatic', rec), ('half adiabatic', rec / 2), ('2 T_inf', 2.0), ('T_inf', 1.0)):
        gw = twr * h
        S = (GAM - 1) ** -0.5 * lam ** 1.25 * M ** 0.5 * gw ** -(N + 0.5) * Re0 ** -0.125
        unit = (GAM - 1) ** 0.5 * lam ** -1.25 * M ** 1.5 * gw ** (N + 0.5) * Re0 ** -0.375     # in units of L*
        print('   %-22s %8.1f %8.4f %8.3f %8.3f %10.3f %12.1f' % (name, twr * TINF, gw, S, S * Ls, unit * L_MM, beta / unit))
        if name == 'adiabatic':
            Rad = 1 / unit
    print('\n   R estimates after (2.27), adiabatic wall, R = beta (R*/L*) / length, beta = %.3f:' % beta)
    for q in (0.1, 0.5, 1.0, 3.0):
        print('     R*/L* = %-4g  R = %7.1f   (previous version, without beta: %6.1f)' % (q, beta * q * Rad, q * Rad))
    print('   R = 1 and 4 at L* = 0.1 m: R* = %.3f and %.3f mm' % (100.0 / (beta * Rad), 400.0 / (beta * Rad)))


if __name__ == '__main__':
    main()
