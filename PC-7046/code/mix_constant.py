"""Linear coefficients for Y, M and B on the Scott density.
These are quadratures, with a finite cut r=L^2, not certified constants.
The leading correction for a nonzero t beyond that cut is kappa*t/L^2
times the asymptotic share of Y. The table retains the uncompensated integral.
"""
from protect import shield,terms,compute,tfintegral,out,np,csv,brentq
import sys

def sample(L,q,N,m):
    r,w,k,n,g,a,lam,W,l,Lv=compute(L,q,N,m,expose=True)
    y=l/(1-l/.804)/(10/81)
    wt=w*r*r*k**4
    results=[]
    for eta,t0 in ((17/144,59.03),(3/16,0.)):
        D=terms([g,a,lam,W,l,Lv],eta)[0]
        Y,h,_,_=terms([shield(g,a,y,4.),a,lam,W,l,Lv],eta)
        base=eta*(tfintegral()-4*np.log(L))
        for model,omega in [('D',1.),('Y',0.),('M',.5),('B',.5*(1-lam)**4)]:
            rest=0. if model=='D' else 1. if model=='Y' else .5
            c0=wt@(omega*D+(1-omega)*Y)+base
            def C(t,tail=True):
                z=t*a*a*W
                return c0+wt@((1-omega)*h*(z/(1+z)))+int(tail)*.804*t*rest/L**2
            t=brentq(lambda x:C(x)-1.274,0.,1500.) if model!='D' else ''
            val=dict(L=L,q=q,N=N,m=m,eta=eta,model=model,C0=c0,t=t0 if model!='D' else 0.,
                     C_cut=C(t0,False),C=C(t0),test_t_for_1_274=t)
            print(L,round(eta,4),model,round(val['C'],8),t,flush=True)
            results.append(val)
    return results

if __name__=='__main__':
    regs=[(48,14,380,16),(80,20,611,22),(88,26,724,25)]
    if '--long' in sys.argv:regs.append((136,26,1120,26))
    rows=[r for x in regs for r in sample(*x)]
    with (out/'mix_constant.csv').open('w',newline='') as f:
        obj=csv.DictWriter(f,fieldnames=list(rows[0]))
        obj.writeheader()
        obj.writerows(rows)
