"""Exact symbolic identities, not a Lean kernel or full convergence proof."""
import sympy as s
v,a,q,b,r,p,j,h,k=s.symbols('v a q b r p j h k', real=True)
V1=v+(a*a-b*b)/(2*q)
D1=v*(a+b)/q+a*a*(a+b)/(2*q*q)-(a**3+b**3)/(6*q*q)
D2=(V1**2-(b*b/(2*q))**2)/(2*b)
D3=b**3/(6*q*q)
DA=a**3/(3*q*q)+v*a/q+V1**2/(2*b)+b/q*(V1+3*b*b/(8*q))
D0=v*a/q+a**3/(3*q*q)-r**3/(q*q)
U=v*(a-r)/q+a*a*(a-r)/(2*q*q)-(a**3-r**3)/(6*q*q)-r**3/(6*q*q)

def step(x,u,t):
    p,v,a=x
    return (p+v*t+a*t*t/2+u*t**3/6,v+a*t+u*t*t/2,a+u*t)

def check(name, expressions):
    res=[s.cancel(z) for z in expressions]
    assert all(z==0 for z in res), (name,res)
    print(f'PASS {name}: {res}')

print('SymPy',s.__version__,'; assumptions q != 0, b != 0 where used')
check('3/8 coefficient',[s.Rational(1,3)-s.Rational(1,8)+s.Rational(1,6)-s.Rational(3,8)])
check('saturated formula (1999 Eqs 20-21)',[D1+D2+D3-DA])
check('unsaturated formula (1999 Eqs 12-13)',[(U-D0).subs(v,(r*r-a*a/2)/q)])
check('saturation boundary join',[(DA-D0.subs(r,-b)).subs(v,(b*b-a*a/2)/q)])
check('exact state transition semigroup',[x-y for x,y in zip(step(step((p,v,a),j,h),j,k),step((p,v,a),j,h+k))])
check('final arc exact terminal state',[x-y for x,y in zip(step((p,a*a/(2*q),a),q,-a/q),(p-a**3/(6*q*q),0,0))])
print('6 identity groups passed. Lean execution: NOT RUN. Global convergence and minimum time: not formally certified.')
