# The solver of the first check of this note (written by Claude Opus 5.6, Anthropic, an AI model, on 24 December 2026), unchanged.
# It reaches v, D and mu from the eigenvalue condition of the tilted generator and uses none of the formulas of dmu.py.
"""Independent route to v, D, mu for overdamped motion (kT=D0=period=1), piecewise-linear V, force F.
Bloch-twisted generator: p' = f p + G, G' = lam p on each segment (f = F - V'), twist p(1)=e^s p(0).
Transfer matrix M(lam,F): det M = e^F, so the exact eigenvalue condition is  tr M(lam,F) = e^s + e^(F-s).
Implicit differentiation at s=lam=0:  v=(e^F-1)/T1,  2D=(1+e^F-2 T2 v^2)/T1,  mu = e^F/T1-(e^F-1)T1F/T1^2,
with T = T0 + T1 lam + T2 lam^2 + ..., T1F = dT1/dF.  None of the I+ / I- formulas of the paper is used.
Works in mpmath reals (mp) and in mpmath intervals (iv)."""
import mpmath as mp
# jets: coefficients of 1, lam, lam^2, phi, lam*phi     (phi = shift of F)
def jm(a,b):
    return (a[0]*b[0], a[0]*b[1]+a[1]*b[0], a[0]*b[2]+a[1]*b[1]+a[2]*b[0], a[0]*b[3]+a[3]*b[0],
            a[0]*b[4]+a[4]*b[0]+a[1]*b[3]+a[3]*b[1])
def ja(a,b): return tuple(x+y for x,y in zip(a,b))
def segment(ctx,f,h):
    """exp(h[[f,1],[lam,0]]) with f -> f+phi, by w = f^2/4+lam;  C=cosh(h sqrt w), S=sinh(h sqrt w)/sqrt w and their w-derivatives"""
    s=f/2; k=abs(s) if ctx is mp else (s if s.a>0 else -s)
    w=s*s; ek=ctx.exp(k*h); C0=(ek+1/ek)/2; S0=(ek-1/ek)/(2*k)
    S1=(h*C0-S0)/(2*w); S2=(h*h*S0/2-3*S1)/(2*w); C1=h*S0/2; C2=h*S1/2
    jet=lambda g0,g1,g2:(g0,g1,g2/2,g1*f/2,g2*f/2)
    C=jet(C0,C1,C2); S=jet(S0,S1,S2); z=f*0
    e=ctx.exp(s*h); pre=(e,z,z,e*h/2,z); half=(s,z,z,z+1/ctx.mpf(2),z); lam=(z,z+1,z,z,z); mh=tuple(-x for x in half)
    return [[jm(pre,ja(C,jm(half,S))),jm(pre,S)],[jm(pre,jm(lam,S)),jm(pre,ja(C,jm(mh,S)))]]
def solve(nodes,F,dps=60,interval=False):
    ctx=mp.iv if interval else mp.mp
    if interval: mp.iv.dps=dps
    else: mp.mp.dps=dps
    ctxm=mp.iv if interval else mp
    F=ctx.mpf(F); X=[ctx.mpf(a) for a,_ in nodes]; V=[ctx.mpf(b) for _,b in nodes]
    M=None
    for i in range(len(X)-1):
        h=X[i+1]-X[i]; f=F-(V[i+1]-V[i])/h; E=segment(ctxm,f,h)
        M=E if M is None else [[ja(jm(E[a][0],M[0][b]),jm(E[a][1],M[1][b])) for b in (0,1)] for a in (0,1)]
    T=ja(M[0][0],M[1][1]); eF=ctx.exp(F) if not interval else mp.iv.exp(F)
    T1,T2,T1F=T[1],T[2],T[4]
    v=(eF-1)/T1; D=(1+eF-2*T2*v*v)/(2*T1); mu=eF/T1-(eF-1)*T1F/(T1*T1)
    # second form for the ratio avoids one division
    R=(1+eF-2*T2*v*v)/(2*(eF-(eF-1)*T1F/T1))
    return dict(R=R,v=v,D=D,mu=mu,T0err=T[0]-1-eF)
