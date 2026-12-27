"""Direct wave at microscopic separation through order h^4.
Use s=p*u where u=t/h. Compute the finite part against the smooth cutoff."""
import sympy as S
from lda_log import V1,V2,V3,V4,W0,W2,W4,p,r,b,dI,phys
u,s=S.symbols('u s',positive=True)
w2=W2-b*u**2*V2/24
w4=(W4-b*V4*(u**4/80+b*u**2/20)/24+
    b**3*V1*V3*u**2/480+b**2*V2**2/8*(u**4/144+b*u**2/30)
    -b**4*V1**2*V2*u**2/576)
f=S.sin(p*u)/u
def invert(W):
 a=0
 for (j,),v in S.Poly(W,b).terms():
  t=f
  for k in range(j): t=t.diff(p).expand()/p
  a+=v*t
 return a.expand()
g2,g4=invert(w2),invert(w4)
f0=f.subs(u,s/p)/p
f2=((g2-dI(f,2)/24).subs(u,s/p)/p).expand()
f4=((g4-dI(g2,2)/24+S.Rational(7,5760)*dI(f,4)).subs(u,s/p)/p).expand()
def average(v):
 c0=c1=s1=0
 for (j,k),g in S.Poly(v.expand(),S.sin(s),S.cos(s)).terms():
  assert j+k==2
  if j==k:s1+=g/2
  else:
   c0+=g/2
   c1+=g*(-1 if j else 1)/2
 return [x.expand() for x in (c0,c1,s1)]
def fp(v):
 w,c,d=average(v)
 H=phys(w.coeff(s,-1))
 M=0
 for f,kind in ((c,'c'),(d,'s')):
  for k in range(-7,15):
   if k>=0:a=S.factorial(k)*(-2*S.I)**(-k-1)
   else:
    m=-1-k
    a=(2*S.I)**m/S.factorial(m)*(S.harmonic(m)-S.EulerGamma-S.log(2)+S.I*S.pi/2)
   M+=f.coeff(s,k)*(S.re(a) if kind=='c' else S.im(a))
 M=phys(M)
 return H,M
k0=4*r**2*p**4/s
j0=k0*(2*f0.diff(s)*f2.diff(s)-s**2/(12*r**2*p**2)*f0.diff(s)**2)
j2=k0*(f2.diff(s)**2+2*f0.diff(s)*f4.diff(s)-s**2/(6*r**2*p**2)*f0.diff(s)*f2.diff(s))
if __name__=='__main__':
 for j in (j0,j2):
  H,M=fp(j)
  print('H',S.apart(H,r))
  m=S.apart(S.cancel(M-H*(S.EulerGamma+S.log(2))),r)
  print('micro - H*(gamma + ln 2)',m)
  print('extra 1/r and 1/(2-r)',m.expand().coeff(r,-1),S.residue(m,r,2)*-1)
  expected=(S.Rational(7,9),S.Rational(1,24),-S.Rational(1,8)) if j==j0 else (-S.Rational(35,36),S.Rational(17,11520),S.Rational(5233,11520))
  assert (S.integrate(S.apart(H,r),(r,0,2)),S.residue(m,r,0),-S.residue(m,r,2))==expected
  print('HFP',S.integrate(S.apart(H,r),(r,0,2)) if H.is_polynomial(r) else 'non-poly')
 print('f2',f2)
 print('diag consistency')
 from lda_log import d4,d2
 for g,z in [(f2,d2),(f4,d4)]:
  assert S.simplify(g.series(s,0,3).removeO().expand().coeff(s,2)*2*p**3+z)==0

