"""Audit finite-shell sums and numerical extrapolations. Run at the repository entry."""
import re,csv,sys
import numpy as np
from pathlib import Path
import mpmath as mp
mp.mp.dps=140
m=mp.mpf
def data(name):
    with open(Path('results')/(name+'.csv'),encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def series(rows,kind):
    u=[]
    for i,row in enumerate(rows):
        k,z=int(row['K']),int(row['Z'])
        assert k==i+1 and z==k*(k+1)*(2*k+1)//3
        nu=m(k)+m('.5')
        Y=m(row[kind])
        tf=4*(m(2)*z*z/3)**(m(1)/3)/mp.pi**2
        true=Y-tf
        if abs(true-m(row[kind+'_minus_TF']))>m('3e-27'): raise ValueError(k)
        u.append((nu,mp.pi**2*Y-8*nu**2/3,true))
    return u
def arcb(X,L):
    p=Path('sources/S')
    if not p.is_file():
        print('Optional ARCB comparison skipped. See README for extraction.');return
    t=p.read_text(encoding='utf8').replace('−','-')
    chunk=t[t.index('n              N                Ro'):t.index('TABLE IV.')]
    chunk2=t.split('TABLE IV.')[-1].split('TABLE V.')[-2]
    for data,ref,n in [(X,chunk,22),(L,chunk2,100)]:
        vals=re.findall(r'(\d+)\s+(\d+)\s+(-?0\.\d{8})',ref)
        assert len(vals)==n,(n,len(vals))
        errors=[]
        for k,z,v in vals:
            i=int(k); assert i*(i+1)*(2*i+1)//3==int(z)
            errors.append((abs(data[i-1][2]+m(v)),i))
        print('ARCB',n,'max error',mp.nstr(max(errors)[0],8),'at shell',max(errors)[1])
        assert max(errors)[0]<m('5e-9')

def fit(u,Y,k0,k1,q,step=1):
    # The leading log slope is fitted as well. No analytic residual coefficient is subtracted.
    f=[(0,1),(0,0)]
    for j in range(1,q+1):
        p=2*m(j)/(1 if Y=='X' else 3)
        if Y=='X' or j%3==0:f.append((p,1))
        f.append((p,0))
    A=mp.matrix([[nu**(-p)*mp.log(nu)**j for p,j in f] for nu,_,_ in u[k0-1:k1:step]])
    rhs=mp.matrix([r for _,r,_ in u[k0-1:k1:step]])
    c,n=mp.qr_solve(A,rhs)
    d=dict(zip(f,c))
    value=(c[1]+m(4)/9-c[0]*mp.log(m(2)/3)/3)/mp.pi**2
    return [c[0],value,d[2,1],n,c[1],d[2,0],d.get((m(2)/3,0),0),d.get((m(4)/3,0),0)]
def parts(name):
    a=data(name)
    def last(sector):
        b=np.array([[float(d[x]) for x in ['cutoff','X','L']] for d in a if d['region']==sector])
        return b[-7:]
    r=last('M')[-1,1:].copy()
    for sector,e in [('N',1),('T',3)]:
        b=last(sector)
        c=np.polynomial.polynomial.polyfit(b[:,0]**-e,b[:,1:],2)
        r+=c[0]
    return (r[0]-r[1]-np.log(2/3)/3)/np.pi**2
def main():
    x=data('extended');l=data('local_quad');l2=data('quad_check')
    assert data('exact')==x[:40] and m(x[0]['X'])==m(5)/8
    X=series(x,'X'); L=series(l,'L')
    arcb(X,L)
    a=max(abs(m(i['L'])-m(j['L'])) for i,j in zip(l,l2))
    b=max(abs(m(i['particle_error'])) for i in l)
    print('binary128 max change, charge residual',mp.nstr(a,9),mp.nstr(b,9))
    assert a<m('3e-25') and b<m('2e-25')
    print('C_D via finite-part quadrature, two resolutions',parts('parts'),parts('parts_check'))
    with open('results/fits.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['term','first_K','last_K','order','stride','leading_ln_nu','C_Hartree',
          'h2_ln_nu','residual_norm','c','h2','h2over3','h4over3'])
        for Y,u,cuts in [
          ('X',X,[(4,22,4,1),(6,40,6,1),(10,80,8,1),(16,104,8,1),(30,104,6,1)]),
          ('L',L,[(4,30,9,1),(8,80,12,1),(20,116,13,1),(31,250,14,2),(40,330,14,3),(70,330,12,3)])]:
            for args in cuts:
                co=fit(u,Y,*args)
                w.writerow([Y,*args,*[mp.nstr(v,22) for v in co]])
                print(Y,args,' '.join(mp.nstr(v,13) for v in co[:4]))
        co=fit(series(l2,'L'),'L',20,116,13)
        print('L (alternative quadrature) 20-116',' '.join(mp.nstr(v,13) for v in co[:4]))
    print('Table values, unrounded CD extracted from published columns:')
    for i in (1,10,22,40,80,100,104):
        print(i,*["%.8f"%float(q) for q in (X[i-1][2],L[i-1][2],m(x[i-1]['C_after_predicted_log'])-m(l[i-1]['C_after_predicted_log']))])
if __name__=='__main__':main()

