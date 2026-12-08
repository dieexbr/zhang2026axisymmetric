"""Keller-box solution of the self-similar hypersonic boundary layer (Crocco form, phi in [0, 1]) and its constants
lambda, delta0, script-L and Mbar. Function form of ../../../notes/kellerbox_port.py (a line-by-line Python port of
matlab/boundarylayer.m of zhang2026axisymmetric); the numerics are unchanged, only N, n, Pr became arguments.

    python3 keller_box.py [N]       prints lambda, delta0, Lscr, Mbar (default N = 400)
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
gamma, TH_FLOOR = 1.4, 1e-10
def pack(F,S,Th,w): Y=np.zeros(4*len(F)); Y[0::4]=F; Y[1::4]=S; Y[2::4]=Th; Y[3::4]=w; return Y
def unpack(Y): return Y[0::4],Y[1::4],Y[2::4],Y[3::4]
def residual(Y,phi,h,phim,n,Pr):
    N=len(phi)-1; F,S,Th,w=unpack(Y)
    Fm=.5*(F[:-1]+F[1:]); Sm=.5*(S[:-1]+S[1:]); Thm=.5*(Th[:-1]+Th[1:]); wm=.5*(w[:-1]+w[1:])
    Ths=np.maximum(Thm,TH_FLOOR); Ss=Sm.copy(); t=np.abs(Sm)<1e-12; Ss[t]=np.sign(Sm[t]+1e-300)*1e-12
    R=np.zeros(4*(N+1))
    R[0:4*N:4]=np.diff(F)/h-phim*Ths**(n-1)/((gamma-1)*Ss)
    R[1:4*N:4]=np.diff(S)/h+Fm/2
    R[2:4*N:4]=np.diff(Th)/h-wm
    R[3:4*N:4]=np.diff(w)/h-((Fm/2)*(1-Pr)*wm-Pr*Ss)/Ss
    R[-4]=F[0]; R[-3]=Th[0]; R[-2]=Th[-1]; R[-1]=S[-1]
    return R
def jac(Y,*a):
    R0=residual(Y,*a); cols=[]
    for k in range(len(Y)):
        d=1e-7*max(1,abs(Y[k])); Yp=Y.copy(); Yp[k]+=d; cols.append((residual(Yp,*a)-R0)/d)
    return sp.csc_matrix(np.array(cols).T),R0
def solve(N,n,Pr,Yi=None,phii=None):
    j=np.arange(N+1); phi=.5*(1-np.cos(np.pi*j/N)); h=np.diff(phi); phim=.5*(phi[:-1]+phi[1:])
    if Yi is None:
        Sg=.525*(1-phi); Thg=.5*phi*(1-phi); wg=.5-phi
        it=phi*np.maximum(Thg,TH_FLOOR)**(n-1)/((gamma-1)*np.maximum(Sg,1e-8))
        Fg=np.r_[0,np.cumsum(.5*(it[:-1]+it[1:])*h)]; Y=pack(Fg,Sg,Thg,wg)
    else:
        Y=pack(*[np.interp(phi,phii,v) for v in unpack(Yi)])
    for _ in range(50):
        J,R=jac(Y,phi,h,phim,n,Pr)
        if np.linalg.norm(R)<1e-12: break
        dY=spl.spsolve(J,-R); ms=np.max(np.abs(dY)/(np.abs(Y)+1e-3))
        Y=Y+(0.4/ms if ms>0.4 else 1.0)*dY
    return phi,Y,np.linalg.norm(R)


def constants(N=400, n=0.76, Pr=0.72):
    """Continuation from n = Pr = 1 (12 steps in n, 8 in Pr), as in boundarylayer.m."""
    phi, Y, r = solve(N, 1.0, 1.0)
    for nk in np.linspace(1.0, n, 12)[1:]: phi, Y, r = solve(N, nk, 1.0, Y, phi)
    for pk in np.linspace(1.0, Pr, 8)[1:]: phi, Y, r = solve(N, n, pk, Y, phi)
    F, S, Th, w = unpack(Y); lam = S[0]
    h = np.diff(phi); Thm = .5*(Th[:-1]+Th[1:]); Sm = .5*(S[:-1]+S[1:]); phim = .5*(phi[:-1]+phi[1:])
    ie = Thm**n/Sm; delta0 = np.sum(ie*h)                     # delta0 = int_0^1 Theta^n / S dphi (midpoints)
    M0m = phim/np.sqrt(gamma*(gamma-1)*Thm)
    Lscr = np.sum((1/M0m**2-1)*ie*h); Mbar = 1/np.sqrt(1+Lscr/delta0)
    return dict(N=N, lam=lam, delta0=delta0, Lscr=Lscr, Mbar=Mbar, residual=r)


if __name__ == '__main__':
    import sys
    c = constants(int(sys.argv[1]) if len(sys.argv) > 1 else 400)
    print("N=%d final residual %.2e" % (c['N'], c['residual']))
    print("lambda=%.5f delta0=%.5f Lscr=%.5f Mbar=%.5f" % (c['lam'], c['delta0'], c['Lscr'], c['Mbar']))
