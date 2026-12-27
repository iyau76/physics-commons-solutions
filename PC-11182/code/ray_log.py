"""Exact rational Laurent arithmetic for the two endpoint residues of
the separated-ray integral. Python and python-flint, SymPy for the final FP.
r=D or r=2-D, v=t/(2D)=2u/(1+u^2), D=2(1+u^2)eta^2.
Each series keeps four powers eta^l,...,eta^(l+6) relative to its own
lower bound. Cancellations only raise the true order; inversions require
a nonzero leading coefficient.
"""
from flint import fmpq_poly as Poly,fmpq as Q
import sympy as s
from math import comb
import sys
class Rat:
 def __init__(self,a=0,b=1):
  if isinstance(a,Rat):
   self.n,self.d=a.n,a.d;return
  a=Poly(a) if not isinstance(a,Poly) else a
  b=Poly(b) if not isinstance(b,Poly) else b
  if not b:raise ZeroDivisionError
  if not a:self.n,self.d=Poly(),Poly(1);return
  g=a.gcd(b) if a.degree()>0 and b.degree()>0 else Poly(1)
  a,b=a//g,b//g
  self.n,self.d=a/b.leading_coefficient(),b/b.leading_coefficient()
 def __add__(self,o):
  o=Rat(o);return Rat(self.n*o.d+o.n*self.d,self.d*o.d)
 __radd__=__add__
 def __neg__(self):return Rat(-self.n,self.d)
 def __sub__(self,o):return self+-Rat(o)
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):
  o=Rat(o);return Rat(self.n*o.n,self.d*o.d)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=Rat(o);return Rat(self.n*o.d,self.d*o.n)
 def __rtruediv__(self,o):return Rat(o)/self
 def __pow__(self,j):
  if j<0:return Rat(self.d**(-j),self.n**(-j))
  return Rat(self.n**j,self.d**j)
 def __bool__(self):return bool(self.n)
 def __repr__(self):return '('+str(self.n)+')/('+str(self.d)+')'
 def sym(self,x):
  def pol(p):return sum(s.Rational(str(v))*x**j for j,v in enumerate(p))
  return pol(self.n)/pol(self.d)
N=4
class Ser:
 def __init__(self,a=0,l=0):
  if isinstance(a,Ser):self.a,self.l=a.a,a.l;return
  if not isinstance(a,list):a=[a]
  self.l=l; self.a=[Rat(x) for x in a[:N]]+[Rat()]*(N-len(a))
 def __add__(self,o):
  o=Ser(o)
  assert (o.l-self.l)%2==0,(self.l,o.l)
  if self.l>o.l:return o+self
  k=(o.l-self.l)//2
  return Ser([x+o.a[i-k] if i>=k else x for i,x in enumerate(self.a)],self.l)
 __radd__=__add__
 def __neg__(self):return Ser([-x for x in self.a],self.l)
 def __sub__(self,o):return self+-Ser(o)
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):
  o=Ser(o)
  def element(i):
   z=Rat()
   for j in range(i+1):
    if self.a[j] and o.a[i-j]:z+=self.a[j]*o.a[i-j]
   return z
  return Ser([element(j) for j in range(N)],self.l+o.l)
 __rmul__=__mul__
 def inv(self):
  assert self.a[0]
  c=[1/self.a[0]]
  for i in range(1,N):
   c.append(-sum((self.a[j]*c[i-j] for j in range(1,i+1)),Rat())/self.a[0])
  return Ser(c,-self.l)
 def __truediv__(self,o):return self*Ser(o).inv()
 def __rtruediv__(self,o):return self.inv()*o
 def __pow__(self,j):
  if j<0:return self.inv()**(-j)
  if j==0:return Ser(1)
  if j==1:return self
  t=self**(j//2); t=t*t
  return t*self if j%2 else t
 def coeff(self,l):
  assert self.l<=l<=self.l+2*(N-1) and (l-self.l)%2==0,(self.l,l)
  return self.a[(l-self.l)//2]
 def __repr__(self):return str((self.l,self.a))

def moments(phase):
 # 1/(2sin(v/2)) and derivatives
 a=[Q(1),Q(1,24),Q(7,5760),Q(31,967680)]
 def deriv(j):
  z=phase**(-1-j)
  for k in range(1,N):
   if 2*k-1>=j:z+=phase**(2*k-1-j)*(a[k]*(-1)**j*comb(2*k-1,j))
  return z
 return [deriv(j) for j in range(5)]
def ends(edge):
 u=Rat(Poly([0,1]))
 D=Ser(2*(1+u*u),2)
 v=2*u/(1+u*u)
 r=2-D if edge else D
 x=r+D*v; y=r-D*v
 def wave(t):
  w=Ser(t,1)
  if edge:
   p=w*(1+w**2/2+3*w**4/8+5*w**6/16)
   tau=-4*w*(1-w**2/6-w**4/40-w**6/112)
  else:
   p=(1-w**2/2-w**4/8-w**6/16)/w
   tau=4*w**3*(Ser(1)/3+w**2/10+3*w**4/56+5*w**6/144)
  return p,tau
 a,h=wave(1-u if edge else 1+u)
 b,j=wave(1+u if edge else 1-u)
 csq=1/(a*b)
 L=-3-(a**(-2)+b**(-2))/2
 L2=L**2+3+3*(a**(-2)+b**(-2))/2+a**(-4)+b**(-4)
 B=(1/(y*y*b*b)-1/(x*x*a*a))/4
 B1=L*B+(1/(x*x*a**4)-1/(y*y*b**4))/2
 def deriv(t,p):
  qx=(4*t-3)/(8*t**4*p**5)
  return qx,-qx/(2*p),-(p**(-1)+26*p**(-3)/3+5*p**(-5))/32
 qx,Tx,qIx=deriv(x,a)
 qy,Ty,qIy=deriv(y,b)
 j0=j2=None
 for sig in [-1,1]:
  C1,C2,C3,C4,C5=moments(h+sig*j)
  V=(a-sig*b)/2
  V1=(1/a-sig/b**1)/2
  V2=-3*V1-(a**(-3)-sig*b**(-3))/2
  d1=V1+V*L
  d2=V2+2*V1*L+V*L2
  v1=-2*(x/a+sig*y/b)
  v2=-4*v1+2*(x/a**3+sig*y/b**3)
  QI=qIx+sig*qIy
  Qt=(qx-sig*qy)/2
  D0=V*C1
  D1=B*C1+d1*C2-V*v1*C3
  D2=((V*(Tx+Ty)+Qt)*C1-(V*QI+B1)*C2+(B*v1-d2)*C3
      +(3*d1*v1+V*v2)*C4-3*V*v1**2*C5)
  weight=4*D*(r*r/v-D**2*v/3)*csq/2
  ray=weight*(D1**2+2*D0*D2)
  if j2 is None:j2=ray; j0=weight*D0**2
  else:j2+=ray; j0+=weight*D0**2
  print('orders',edge,sig,D0.l,D1.l,D2.l,ray.l,flush=True)
 # |dv/dw| where w=sqrt(1-v^2)
 jac=(1-u**2)/(2*u)
 return [j.coeff(0)*jac for j in [j0,j2]]
def integrate(f):
 u,t,w=s.symbols('u t w',positive=True)
 def even(p):
  assert all(not p[i] for i in range(1,len(p),2))
  return sum(s.Rational(str(p[i]))*t**(i//2) for i in range(0,len(p),2))
 expr=s.factor(s.cancel((even(f.n)/even(f.d)).subs(t,(1-w)/(1+w))))
 print('rational',expr,flush=True)
 p=s.apart(expr,w)
 print('partial',p,flush=True)
 # all double or higher poles, no simple poles
 pd=0
 for term in s.Add.make_args(p):
  if term.is_polynomial(w):
   pd+=s.integrate(term,w);continue
  coeff,qq=term.as_independent(w,as_Add=False)
  base,exp=qq.as_base_exp()
  assert exp.is_Integer and exp<-1 and base.diff(w).is_number,(base,exp)
  pd+=coeff*base**(exp+1)/(base.diff(w)*(exp+1))
 pd=s.factor(s.cancel(pd))
 print('primitive',pd,flush=True)
 assert s.cancel(pd.diff(w)-expr)==0
 assert pd.is_rational_function(w)
 def const(f,v):
  return f.series(v,0,1).removeO().expand().coeff(v,0).simplify()
 out=const(pd.subs(w,s.sqrt(1-u**2)),u)-const(pd,w)
 print('FP',out,flush=True)
 return out
if __name__=='__main__':
 res=[]
 for edge in [False,True]:
  x=ends(edge)
  res.append([integrate(f) for f in x])
 print(res)
 total0=s.Rational(7,9)+2*(res[0][0]+s.Rational(1,24))+s.Rational(2,3)*(res[1][0]-s.Rational(1,8))
 total2=-s.Rational(35,36)+2*(res[0][1]+s.Rational(17,11520))+s.Rational(2,3)*(res[1][1]+s.Rational(5233,11520))
 print('X totals',total0,total2,float(total2))

 assert res==[[Q(1,12),-Q(6061,201600)],[-Q(1,4),Q(5233,5760)]]
 assert total0==s.Rational(7,9) and total2==-s.Rational(677,5600)

