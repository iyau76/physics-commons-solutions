"""PC-006156. Check the bump, its moments and the conversion of coefficients.
python code/pc6156_weight.py
Needs python-flint. No atomic data or asymptotic fits enter the calculation.
"""
from flint import ctx,arb,acb
from pathlib import Path
import json,csv
ctx.prec=192
out=Path(__file__).resolve().parents[1]/'results'
def wt(t):
    if t>1 and t<2:return (-1/((t-1)*(2-t))).exp()
    if t<=1 or t>=2:return arb(0)
    raise ValueError('indeterminate endpoint')
def moments(a=160):
    # t=1+u. Analytic integration on the truncated real segment in t.
    d=arb(1)/a
    tail=2*d*arb(-a).exp()
    def f(g,bound):
        def fun(t,analytic):
            return (-1/((t-1)*(2-t))).exp()*g(t,analytic)
        val=acb.integral(fun,1+d,2-d,abs_tol=arb(2)**(-164),rel_tol=arb(2)**(-164))
        assert val.imag.contains(0) and val.real.is_finite()
        return val.real+arb(0,bound*tail)
    I0=f(lambda t,an:1,1)
    I=f(lambda t,an:t,2)
    J=f(lambda t,an:t*t.log(analytic=an),2)
    assert (3*I0-2*I).contains(0) and 0<I and 0<J<I*arb(2).log()
    return I0,I,J,J/I

def finite(M):
    S=V=T=H=arb(0)
    for Z in range(M,2*M+1):
        t=arb(Z)/M
        w=wt(t)
        assert w>=0 and (w==0)==(Z==M or Z==2*M)
        S+=w*Z
        V+=w
        T+=w*(Z*arb(Z).log())
        H+=w*Z*t.log()
    assert S>0 and (2*S-3*M*V).contains(0)
    assert (T-H-S*arb(M).log()).contains(0)
    # The normalized map R -> sum w Z R / S is a positive contraction.
    # Its norm is attained at the constant sequence.
    return S/M**2,T/S-arb(M).log()

def main():
    exact=moments()
    assert all(u.overlaps(v) and u.rad()<arb('1e-42') for u,v in zip(exact,moments(188)))
    I0,I,J,c=exact
    a=-arb(17)/(108*arb.pi()**2)
    gap=arb(5)/(54*arb.pi()**2)
    assert (a+1/(4*arb.pi()**2)-gap).contains(0)
    print('I0, I1, J1, J1/I1',I0,I,J,c,sep='\n')
    print('coefficient of log M',a,'linear shift after centering at log M',a*c)
    rows=[]
    for M in [2,3,4,8,16,32,64,128,256,512,1024,2048]:
        x,y=finite(M)
        rows.append(dict(M=M,weight_Z_over_M2=str(x),log_offset=str(y),
                     err_weight=str((x-I).abs_upper()),err_offset=str((y-c).abs_upper())))
        if M in (16,64,256,1024):print(M, float((x-I).abs_upper()),float((y-c).abs_upper()))
        if M>=1024:
            assert abs(x-I)<arb('1e-40') and abs(y-c)<arb('1e-40')
    with (out/'pc6156_weight.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    stats=dict(I0=I0,I1=I,J1=J,offset=c,Delta_log=a,linear_shift=a*c,relative_to_conjecture=gap)
    (out/'pc6156_moments.json').write_text(json.dumps({k:str(v) for k,v in stats.items()},indent=2)+'\n',encoding='utf8')
    print('CERTIFIED: weight moments and finite-sum tests only')
if __name__=='__main__':main()
