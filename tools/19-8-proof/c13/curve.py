import json, math, numpy as np, sys
from scipy.optimize import brentq
from fractions import Fraction as F
words=json.load(open('words13.json'))
def mk(w):
    L=sorted(set(w)); cnt=[w.count(l) for l in L]
    def pts(x):
        vals=[math.pi/13+xi for xi in x]; vals.append((math.pi-sum(c*v for c,v in zip(cnt,vals)))/cnt[-1])
        g=[vals[L.index(w[t])] for t in range(13)]
        Gam=np.cumsum([0]+g[1:]); v=(-1)**np.arange(13)*np.exp(1j*Gam)
        P=np.zeros(13,complex); P[[(7*t)%13 for t in range(13)]]=np.r_[0,np.cumsum(v)[:-1]]
        return P, v.sum(), vals
    return pts
def count(P,rel=1e-9):
    d=sorted(abs(P[i]-P[j]) for i in range(13) for j in range(i+1,13))
    c=1
    for a,b in zip(d,d[1:]):
        if b-a>rel*max(1e-300,b): c+=1
    return c
def scan(i,q,radii=(1e-2,1e-3,1e-4,1e-5)):
    w=words[i]; pts=mk(w); xs=[math.pi*float(f-F(1,13)) for f in q[:-1]]
    # solutions on the sup-norm circle of radius r: parametrize perimeter
    for r in radii:
        def x_of(s):
            side=min(3,int(s//2)); t=s-2*side-1
            u=[(1,t),(-t,1),(-1,-t),(t,-1)][side]
            return [xs[0]+r*u[0], xs[1]+r*u[1]]
        S=np.linspace(0,8,4001)[:-1]
        # closure has two components; find s where |Z| has a local min near 0
        Zs=np.array([pts(x_of(s))[1] for s in S])
        A=np.abs(Zs)
        for m in range(1,len(S)-1):
            if A[m]<A[m-1] and A[m]<=A[m+1] and A[m]<20*r*(S[1]-S[0]):
                # refine with Nelder-Mead in s
                from scipy.optimize import minimize_scalar
                res=minimize_scalar(lambda s:abs(pts(x_of(s))[1]),bracket=(S[m-1],S[m],S[m+1]))
                P,Z,vals=pts(x_of(res.x))
                print(f'r={r:g} s={res.x:.6f} |Z|={abs(Z):.1e} letters/pi={[round(v/math.pi,6) for v in vals]} count={count(P)} {count(P,1e-6)}')
if __name__=='__main__':
    scan(8,[F(0),F(1,3),F(1,3)])
