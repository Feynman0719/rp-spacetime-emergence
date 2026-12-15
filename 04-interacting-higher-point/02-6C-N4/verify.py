"""Audit of the archived output with no imports from the simulation code.
Run from the unpacked 6C-N4 folder with python3 -B verify.py.
The decimal audit of a printed number is not an interval bound for an integral.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import pi,exp,sqrt,log
import csv,hashlib,json
from scipy.integrate import quad
from scipy.special import i1
import mpmath as mp
getcontext().prec=65
mp.mp.dps=55
root=Path(__file__).resolve().parent
def load(s):return json.loads((root/s).read_text())
@lru_cache(None)
def table(s):
    with (root/'results'/(s+'.csv')).open() as src:return list(csv.DictReader(src))
def digest(p):return hashlib.sha256((root/p).read_bytes()).hexdigest()
def info(s,n,z):print(s,n,'max_abs_or_scaled_error','%.4g'%float(z))
def key(r,keys):return tuple(r[k] for k in keys.split())
def close(x,y):return abs(x-y)/max(abs(x),abs(y),D('1e-560'))
assert __debug__
a,b=load('data_hashes.json'),load('repeat/data_hashes.json')
assert a==b and all(digest(i)==a[i] for i in a)
assert load('repeat/comparison.json')['equal']
env=load('environment.json')
assert env['sources']==load('repeat/environment.json')['sources']
assert all(digest('code/'+k)==v for k,v in env['sources'].items())
assert load('summary.json')==load('repeat/summary.json')
assert len(a)==len(list((root/'results').rglob('*.csv')))+len(list((root/'results').rglob('*.json')))+len(list((root/'figures').glob('*.png')))
print('Archived and repeat hashes verified',len(a),'programs',len(env['sources']))
for s,n in load('summary.json')['suites'].items():
    t=load('results/'+s+'/summary.json')
    assert all(t['checks'].values()) and n['checks']==len(t['checks'])
    assert all(len(table(s+'/'+k))==i for k,i in t['rows'].items())
print('Suite checks, row counts',load('summary.json')['total'])
# Independent adaptive radial integration, then k=m*x instead of Bessel K.
def frm(m):
    return (4*pi*pi/m)*quad(lambda r:r*r*exp(1-1/(1-(r/.7)**2))*i1(m*r),0,.7,epsabs=1e-15)[0]
def prop(m,u):
    return m*m/(4*pi*pi)*quad(lambda x:x*x*exp(-m*u*sqrt(1+x*x))/sqrt(1+x*x),0,float("inf"),epsabs=1e-65,epsrel=1.e-12)[0]
def entry(j,u):
    def one(l):return frm(sqrt(l))**2*prop(sqrt(l),u)*(1-l)**j
    return .4*quad(one,4,5,epsabs=1e-46,epsrel=5.e-11)[0]+(one(1) if not j else 0)
err=[]
for r in table('distance/two_point'):
    if float(r['L']) not in (.75,1.,5.,10.):continue
    for j,f in enumerate(['YY','XY','XX']):err.append(abs(entry(j,2*float(r['L']))/float(r[f])-1.))
info('KL entries via independent spatial momenta',len(err),max(err))
assert max(err)<2e-11
err=[]
for r in table('distance/competition'):
    a,b,c=(D(r[f]) for f in ('Q11','Q13','Q33'))
    assert a>0 and c>0
    e=abs(b*b/(a*c))
    err.append(abs(e.ln()-D(r['log_ratio'])))
    assert (e>1)==(D(r['log_ratio'])>0)
    if r['sign']!='log':assert (e>1)==(D(r['sign'])<0)
    assert close(c,sum(D(r[q]) for q in ('wick','six_4plus2','sixth')))<D('1e-14')
info('1-3, log ratio',len(err),max(err));assert max(err)<D('2e-13')
ranks=[]
for s in ['distance/degree2','gram/quadratic','gram/harmonic','spectrum/noncompact_quadratic']:
    for r in table(s):
        x,y,z,det=[D(r[k]) for k in ('QXX','QXY','QYY','det')]
        assert ((x*z-y*y)<0)==(det<0)
        e=abs(x*z-y*y-det)/max(abs(x*z),abs(y*y))
        ranks.append(e)
info('2-2, determinants',len(ranks),max(ranks));assert max(ranks)<D('1e-14')
res=[]
for row in table('pade/filtered'):
    u=next(r for r in table('spectrum/polynomial') if r['sigma']=='band' and key(row,'N distance')==key(r,'N distance'))
    a,b,c=(D(row[j]) for j in ('Q11','Q13','Q33'))
    assert a>0 and b*b/(a*c)>=D(row['lower'])*(1-D('1e-13'))
    res.extend(close(D(u[k]),D(row[k])) for k in ('Q11','Q13','Q33','ratio'))
info('Radial vs phase-space Legendre series',len(res),max(res));assert max(res)<D('1e-9')
for s in ['spectrum/optimal','spectrum/projection']:
    for r in table(s):
        if s.endswith('optimal'):
            a,b,c=(D(r[k]) for k in ('pole_cost','filtered_cost','Q33'))
            assert close((a+b)/c,D(r['unrestricted']))<D('1e-13')
            assert D(r['unrestricted'])>=max(D(r['raw_g']),D(r['filtered']))
        else:assert D(r['filtered'])>=D(r['radial'])
print('Spectral projection constraints verified')
# Decimal Rayleigh quotients on saved optimized degree 1..4 compressions.
A=table('gram/selected_matrices');U=table('gram/optimizers')
g='full normal law';err=[];ed=[]
for p in table('gram/degrees'):
    if float(p['nu'])!=0 or float(p['L'])!=.75:continue
    v={int(j['index']):D(j['coef']) for j in U if key(j,g+' degree')==key(p,g+' degree')}
    z=[D(0),D(0)]
    for r in A:
        if key(r,g)!=key(p,g):continue
        i,j=int(r['i']),int(r['j'])
        if i not in v or j not in v:continue
        for a,f in enumerate(['reflected','ordinary']):z[a]+=D(r[f])*v[i]*v[j]*(1 if i==j else 2)
    assert z[1]>0 and (z[0]<0)==(int(p['degree'])>=2)
    err.append(abs(z[0]/z[1]-D(p['generalized'])));ed.append(abs(z[1]-1))
info('Ordinary normalization',len(ed),max(ed));info('Appell Rayleigh quotients',len(err),max(err))
assert len(err)==32 and max(err)<D('1e-15') and max(ed)<D('1e-10')
def mineig(rows,ids,field):
    n=len(ids);H=mp.matrix(n);slot={k:j for j,k in enumerate(ids)}
    for r in rows:
        i,j=int(r['i']),int(r['j'])
        if i in slot and j in slot:H[slot[i],slot[j]]=H[slot[j],slot[i]]=mp.mpf(r[field])
    return mp.eigsy(H,eigvals_only=True)[0]
errors=[]
for p in table('nonlinear/hankel'):
    if float(p['amplitude'])!=.3 or float(p['step'])!=1/64:continue
    d=int(p['degree'])
    val=mineig(table('nonlinear/selected_matrix'),[i for i in range(12) if i%4<d],'normalized')
    assert (val<0)==(d>=2)
    errors.append(abs(val-mp.mpf(p['min'])))
for q in table('angular/laguerre'):
    if int(q['size'])!=8 or float(q['shift']) not in (0,2):continue
    r=[i for i in table('angular/hankel') if key(q,'normal shift')==key(i,'normal shift')]
    val=mineig(r,list(range(8)),'sum')
    errors.append(abs(val-mp.mpf(q['candidate_min'])))
for p in table('exchange/two_by_two'):
    a,b,c=map(mp.mpf,key(p,'G00 G01 G11'))
    ev=(a+c-mp.sqrt((a-c)**2+4*b*b))/2
    assert (ev<0)==(p['class']=='1')
    errors.append(abs(ev-mp.mpf(p['min'])))
info('High-precision eigenvalues from saved inputs',len(errors),max(errors))
assert len(errors)==14 and max(errors)<mp.mpf('1e-15')
for r in table('nonlinear/precise_difference'):
    d=Fraction(r['step'])
    weights=[1,-4,6,-4,1]
    plus=[max(0,3-j)*d for j in range(5)]
    s=sum(a*(4*z**2+2*z**4) for a,z in zip(weights,plus))
    assert s==-4*d*d+46*d**4
    extra=Fraction(3,10)**4*Fraction(529,2520)**3*s
    assert abs(extra-Fraction(r['product']))<Fraction(1,10**36)
print('Finite differences verified over rational numbers')
assert all(Fraction(i['exact_min'])>0 and float(i['final_margin'])>0 for i in table('logic/paths'))
assert all(int(i['columns'])==int(i['rank']) for i in table('logic/jets'))
print('Saved tilted separation margins and jet ranks verified')
# Rational light-cone coordinates rather than hyperbolic boost matrices.
for r in table('cone/boost'):
    f=r['model']
    if int(r['step'])==0:
        E=Fraction(1); p=[Fraction(r[t]).limit_denominator(20) for t in ('p1','p2','p3')]
    else:
        j=int(r['step'])-1
        f0=3 if f!='bad_axis' else 4
        a=(E+p[j])/f0;b=(E-p[j])*f0
        E=(a+b)/2;p[j]=(a-b)/2
    assert E==Fraction(r['exact_H']) and E*E-sum(t*t for t in p)==Fraction(r['invariant'])
    assert max(abs(float(x)-float(r[k])) for x,k in zip([E,*p],('H','p1','p2','p3')))<1.e-14
print('Light-cone coordinates over rationals',len(table('cone/boost')))
# Integral over lambda directly, closed four-dimensional position kernel.
from scipy.special import kv
def kgcorr(m,t):return m*kv(1,m*t)/(4*pi*pi*t)
err=[]
for row in table('insertion/two_ranks'):
    t=2*float(row['eps']);z=kgcorr(1,t)+.4*quad(lambda l:kgcorr(sqrt(l),t),4,5)[0]
    err.append(abs(z/float(row['variance'])-1))
    assert z<=float(row['norm_sq'])<=3*z
for row in table('insertion/bounds'):
    t=2*float(row['eps']);a=float(row['a'])
    if t<.05:continue
    z=quad(lambda l:kgcorr(sqrt(l),t)*l**(-a),1,float('inf'),epsrel=2e-12,epsabs=1.e-14,limit=350)[0]
    err.append(abs(z/float(row['covariance'])-1))
info('Insertion norms, direct lambda integral',len(err),max(err));assert max(err)<2.e-11
for row in table('tube/doubling'):
    assert Fraction(row['after'])==1-Fraction(int(row['k'])-1,int(row['k'])*2**int(row['step']))
for row in table('tube/tree'):
    assert int(row['max_points'])==int(row['min_points'])==2+2**(int(row['depth'])+1)
print('Strip widths and duplication depths verified')
errs=[]
for row in table('eighth/gram'):
    a,b,c=map(mp.mpf,key(row,'QXX QXY QYY'))
    # rationalized smaller eigenvalue
    ev=2*(a*c-b*b)/(a+c+mp.sqrt((a-c)**2+4*b*b))
    assert (ev<0)==(float(row['log10ratio'])>0)
    errs.append(abs(ev/mp.mpf(row['min'])-1))
info('Eighth-order Gram eigenvalues',len(errs),max(errs));assert max(errs)<mp.mpf('1e-10')
errs=[]
for row in table('eighth/harmonic'):
    scan=[r for r in table('eighth/angle_scan') if r['distance']==row['distance']]
    if not scan:continue
    assert len(scan)==32
    for f in ('XY','YY'):
        coeff=sum(mp.mpf(r[f])*mp.exp(-mp.j*mp.pi*i/2) for i,r in enumerate(scan))/32
        errs.append(abs(coeff/mp.mpf(row['Q'+f+'8'])-1))
info('32-angle Fourier coefficients',len(errs),max(errs));assert max(errs)<mp.mpf('1e-9')
# Compare rational "width" recursion to the implementation via a closed product
# and an independent harmonic mean of log amplitude.
for r in table('strings/width'):
    k=int(r['start_to_real']);ell=int(r['minus_log2'])
    l=Fraction(1,2**ell);V=0
    for j in range(k):
        prev=l
        l=min(1,l*Fraction(2*(j+2)**2-1,(j+2)**2))
        V+=(l-prev)**2
        assert 3*V<=l*l and (l==1)==(j==k-1)
    assert abs(float(V)-float(r['variance']))<1.e-15
for r in table('strings/walk'):
    d,h,new,v=map(float,key(r,'deficit halfwidth next variance'))
    assert abs(d+h-new)<1.e-14 and 3*v<=new**2*(1+1e-13)
print('Adaptive strip variance and exact stopping depth',len(table('strings/walk')))
for row in table('strings/cuts'):
    n,b,c=map(D,key(row,'original double_leg_norm outer_norm'))
    assert n<b*c and close(n/(b*c),D(row['cauchy_ratio']))<D('5e-14')
from math import factorial
def oddfact(n):return factorial(2*n)//(2**n*factorial(n))
for row in table('limits/chaos'):
    m,j=int(row['p'])//2,int(row['degree'])
    p0=mp.power(mp.mpf(oddfact(m*j)),1/mp.mpf(2*m))/mp.sqrt(factorial(j))
    assert abs(p0/mp.mpf(row['pair_bound'])-1)<mp.mpf('1e-13')
    if j==1:assert abs(p0/mp.mpf(row['norm'])-1)<mp.mpf('1e-13')
print('Complex Wick split and Hermite pair counts',len(table('strings/cuts')),len(table('limits/chaos')))
errs=[]
for row in table('limits/planar'):
    if row['log2_P'] not in ('2','10','30'):continue
    g=mp.mpf(row['gamma']);a=mp.mpf(2)**(-2*int(row['log2_P']))
    val=mp.sqrt(mp.exp(a)*mp.gammainc(1-g,a,mp.inf)*a**(g-1)/(4*mp.pi))
    errs.append(abs(val/mp.mpf(row['norm'])-1))
info('Transverse estimate via mpmath',len(errs),max(errs));assert max(errs)<mp.mpf('1e-13')
for row in table('limits/all_orders'):
    k=int(row['inner']);total=Fraction(row['exact_sum'])
    assert total<4 and sum((Fraction(1,3**j) for j in range(k)))==total
    assert Fraction(row['exact_margin'])>0
# The contact example: bound (1.28) without quadrature by the minimum of -K.
l=mp.mpf(1)/8;v=l**4
b0=mp.exp(-((1+l)**2+3*l*l))*mp.cos(mp.pi*l)**4
amp=(mp.exp(-2*v)*v*v*mp.mpf('.8')**2*((1-mp.exp(-8*mp.pi**2))/2)**2/mp.e)
for row in table('limits/cubature'):
    t=mp.mpf(row['Q'])
    assert -amp*mp.sinh(1)<t<-amp*mp.sinh(b0)<0
print('Hidden mark bound for Q',mp.nstr(-amp*mp.sinh(1),10),mp.nstr(-amp*mp.sinh(b0),10))
errs=[]
for row in table('limits/rotated_clusters'):
    a,b,c=map(D,key(row,'direct imaginary returned'))
    assert a>0 and c>0
    errs.append(((a-c)**2+b**2).sqrt()/c)
info('Complex rotations of outer clusters',len(errs),max(errs))
assert max(errs)<D('8e-10')
for row in table('limits/induction'):
    n,k,i,j=map(int,key(row,'order ends lower_order clips'))
    assert i==2*k and n==2*k+j and j in [1,2]
    assert Fraction(row['cost'])==Fraction(5,2)*j*(j+1)/2
    assert Fraction(row['margin'])==4*j-Fraction(row['cost'])>0
    if j==2:assert int(row['final_sign'])==-1
print('Cluster induction',len(table('limits/induction')))
# Pair tests. The two terms on each diagonal use logs in separate columns.
base={key(r,'zeta pole normal layout N'):r for r in table('heat/integrals')}
errs=[]
for r in table('heat/gram'):
    i=base[key(r,'zeta pole normal layout N')]
    x1,x2,x12=map(float,key(r,'log_q11 log_q22 log_q12'))
    w1,w2,c1,c2,c12=map(float,key(i,'wick1 wick2 conn1 conn2 conn12'))
    kap=log(float(r['kappa']))
    def ladd(a,b):
        t=max(a,b)
        return t+log(exp(a-t)+exp(b-t))
    v1=ladd(w1,kap+c1);v2=ladd(w2,kap+c2);o=kap+c12
    val=o-.5*(v1+v2);eig=1-exp(val)
    assert int(val>0)==int(r['negative'])
    errs.append(max(abs(x1-v1),abs(x2-v2),abs(x12-o),abs(float(r['log_corr'])-val),
                    abs(float(r['normalized_min'])-eig)/max(1.,abs(eig))))
info('Nonlocal heat pair tests',len(errs),max(errs))
assert max(errs)<1.e-10
for r in table("heat/certified"):
    bound=Fraction(8,3)**(int(r['N'])//2)*Fraction(r['kappa'])/10**16/int(r['N'])**10
    assert int(bound>1)==int(r['rigorous_negative'])
    if int(r['N'])>=300:assert bound>1
print('Finite shell inequalities, exact rational arithmetic',len(table('heat/certified')))
for r in table('heat/edge'):
    i=int(r['i']);j=int(r['j'])
    assert abs(float(r['predicted_slope_fit'])+sqrt(2*(i*i+j*j+4.)))<=3.e-11
    assert abs(float(r['log_power'])-.75)<1.1e-7
for r in table('heat/delayed'):
    a,b,c=map(D,key(r,'log_q11 log_q22 log_q12'))
    assert abs(c-(a+b)/2-D(r['log_corr']))<D('1.e-10')
print('Threshold exponents and translated cross ratios',len(table('heat/edge')),len(table('heat/delayed')))
# Gross estimates for the sign in (4.7).
M=sum(pi**2/2*.7**4*((j/8)**4-((j-1)/8)**4)*exp(1-1/(1-(j/8)**2)) for j in range(1,8))
a0=2*pi**2*exp(3)*.35**3/7/.17**3+4*pi**2*(2*sqrt(pi/2)/(4*pi**2)*(1+15/8+105/128))**3
assert M>.17 and a0<500 and 1+.4*exp(.7*(sqrt(5)-1))<2
print('Radial estimates in section 4',round(M,9),round(a0,6))

errs=[]
for r in table('outer/recut'):
    ar,ai,br,bi=map(D,key(r,'old_r old_i new_r new_i'))
    err=(((ar-br)**2+(ai-bi)**2)/(ar**2+ai**2)).sqrt()
    assert abs(err-D(r['relative']))<D('1e-15')
    assert 0<D(r['cauchy'])<=1
    errs.append(err)
info('Symmetric smears with fixed outer fields',len(errs),max(errs))
assert max(errs)<D('1.39e-12')
for r in table('outer/powers'):
    g,a,b,z,q=map(Fraction,key(r,'gamma alpha strip_b order_beta slack'))
    assert (a<3+g)==bool(int(r['R3']))
    if a<3+g:assert 1<b<z<=2 and q==3+g-z*a>0
    assert int(r['R2'])<=int(r['R3'])
print('Moment-order margins, exact rational arithmetic',len(table('outer/powers')))
errs=[]
for r in table('outer/strip'):
    b,x,y=map(mp.mpf,key(r,'b real_angle y'))
    # Re-evaluate the narrow strip via the phase at high precision without subtracting pi/2.
    d=mp.atan(mp.cos(b*x)/mp.sinh(b*y))
    z=d
    for i in range(int(r['steps'])):
        h=min(mp.pi/2-z,z*(1-mp.mpf(1)/(i+2)**2))
        assert z-h>d/9
        z+=h
    assert abs(z-mp.pi/2)<mp.mpf('1e-42')
    errs.append(abs(d/mp.mpf(r['deficit'])-1))
info('Adaptive strips, including y=90',len(errs),max(errs))
assert max(errs)<mp.mpf('2e-13')
# Independent checks of the highest mode argument and adapted kernels.
for t in table('highest/degree'):
    m,s,c,lo,x,hi,w,sg=map(int,key(t,'m s factors min_L min_L_at_h_equal_m max_L extremal_corner same_sign'))
    assert m==4*s and c==6*s and hi==lo==2*m and 2*x==5*m and abs(w)==1
for t in table('highest/derivative'):
    m,a,b,l,e,q,z=map(int,key(t,'m a b spin cost margin forced_zero'))
    assert l-e==q and z==int(a<m//4)
for t in table('highest/ranks'):
    m,L,d,e,dim,z=map(int,key(t,'m L deg_u deg_v nullity direct_if_nonnegative'))
    if L>=2*m:assert dim==int(L==2*m and d==e)
    if z!=-1:assert dim==z
print('Angular degree and finite field dimensions',len(table('highest/ranks')),len(table('highest/degree')))
errs=[]
for t in table('highest/majorant'):
    m,u,y=map(mp.mpf,key(t,'spin mass y'))
    tag=(int(m),str(u))
    assert mp.mpf(t['quotient'])<=1+mp.mpf('1.e-9')
    errs.append(float(abs(mp.mpf(t['diagonal'])/mp.besselk(m,u*mp.exp(-y))-1)))
info('Short-distance Bessel diagonals',len(errs),max(errs))
assert max(errs)<1.e-12
assert min(float(r['gap_min']) for r in table('highest/kernels'))>-1.e-10
for r in table('product/modes'):
    assert D(r['exact_formula'])>0 and close(D(r['exact_formula']),D(r['fourier']))<D("1e-40")
pm={}
errs=[]
for t in table('product/gram'):
    k=key(t,'degree sigma2 eta normal T')
    x,y,z=map(D,key(t,'scaled_11 scaled_12 scaled_22'))
    pm[k]=1-y/(x*z).sqrt()
    errs.append(abs(pm[k]-D(t['normalized_min'])))
info('Lognormal and polynomial Hankel minors',len(pm),max(errs))
assert max(errs)<D("5e-14")
def ball(s):
    mid,rad=s.strip('[]').split(' +/- ')
    return Fraction(mid),Fraction(rad)
for t in table('hidden/other'):
    d,s,r,T=key(t,'degree sigma2 normal T')
    x,z=ball(t['normalized_min'])
    u=D(x.numerator)/D(x.denominator)
    assert abs(x)>z and ((x>0)==(t['sign']=='1'))
    assert abs(pm[d,s,'0.5',r,str(float(T))]-u)<D('2e-14')
# Recover negative signs over rationals. This does not import the Arb calculation.
grams={}
for r in table('hidden/gram'):
    k=key(r,'normal T0 spacing')
    grams[k,int(r['index'])]=[ball(r[f]) for f in ['scaled_wick','scaled_conn_unit']]
pivot={}
for t in table('hidden/pivots'):
    case=key(t,'normal T0 spacing eta')
    n=int(t['size']);sign=int(t['sign'])
    for f in ('determinant','pivot'):
        mid,rad=ball(t[f])
        assert sign*mid>rad
    pivot[case,n]=sign
for t in table('hidden/minors'):
    assert int(t['sign'])==1
    mid,rad=ball(t['normalized_min'])
    assert mid>rad
coef={}
for t in table('hidden/witness'):
    k=key(t,'normal T0 spacing eta')
    coef[k,int(t['index'])]=Fraction(int(t['numerator']),int(t['denominator']))
detected=0
for t in table('hidden/first'):
    k=key(t,'normal T0 spacing eta')
    n=int(t['first_size'])
    if n==0:
        assert all(pivot[k,j]==1 for j in range(1,1+max(j for kk,j in pivot if kk==k)))
        continue
    detected+=1
    assert pivot[k,n]==-1 and all(pivot[k,j]==1 for j in range(1,n))
    lo,dl=ball(t['eig_lower']);hi,dh=ball(t['eig_upper'])
    assert lo+dl<hi-dh and hi+dh<0
    num,rad=Fraction(0),Fraction(0)
    for j in range(2*n-1):
        c=sum(coef[k,i]*coef[k,j-i] for i in range(max(0,j-n+1),min(n,j+1)))
        (x,r1),(y,r2)=grams[k[:3],j]
        u=Fraction(k[3])**2
        num+=c*(x+y*u);rad+=abs(c)*(r1+r2*u)
    published,precision=ball(t['quadratic'])
    assert num+rad<0 and abs(num-published)<=rad+precision
    mid,rad0=ball(t['smooth_upper'])
    assert mid+rad0<0
    # Bound the exponential from above using a Taylor series at 1.
    from math import factorial
    eu=sum((Fraction(1,factorial(j)) for j in range(52)),Fraction(0))+Fraction(2,factorial(52))
    # T0 + 2*j*h is integral on every archived grid.
    def exponent(j):
        e=Fraction(k[1])+2*j*Fraction(k[2])
        assert e.denominator==1
        return int(e)
    # Use an upward 50-place rational at 1 to reduce the denominator.
    eub=Fraction(1+(eu*10**50).__floor__(),10**50)
    length=sum(abs(coef[k,i])*eub**exponent(i) for i in range(n))
    bound=10**6*length**2/10**int(t['minus_log10_eps'])
    assert num+rad+bound<0
print('Enclosed adjacent minors',len(table('hidden/minors')),'rational negative vectors and smooth support bounds',detected)
assert detected==24

# Relative-coordinate bounds in Sec. 1.24, and the three binary factors in 1.25
for t in table('jet/lines'):
    m,q1,q2,r,l,h,pp,low,high=map(int,t.values())
    assert r==2*q1+q2 and h==max(0,l+1-r) and low==max(m,2*r-m)
    if 2*q1==2*q2==m:assert low>high
    if low<=high and 2*q1+2==m==2*q2:assert m<=8
for t in table('jet/six_points'):
    m,l,k,q,r,p=map(int,t.values())
    assert q==l-m and r==max(0,2*l+1-6*q)
for t in table('jet/orders'):
    g=Fraction(t['gamma']);a,b=map(int,key(t,'a a1'))
    j2=int(t['diag2']);j3=int(t['diag3'])
    assert j2%8==j3%8==0 and j2<4+4*a and j3<=4*a+6*(1-g)
    assert int(t['m22'])<=2*(a+b) and int(t['m13'])<=2*a+2*(g<=Fraction(1,3))
print('Two-block exponents, six projective points and three factors checked')
pairs={}
for t in table('resolved/bounds'):
    cl=key(t,'pole T offset eta')
    x,r=ball(t['lower']);y,s=ball(t['upper'])
    assert 0<x-r<=y+s
    pairs[cl,int(t['j'])]=(x-r,y+s)
cnt=0
for t in table('resolved/cert'):
    cl=key(t,'pole T offset eta')
    e=Fraction(1)
    a,b,c=[pairs[cl,k] for k in range(3)]
    detmax=a[1]*c[1]-b[0]**2
    assert (detmax<0)==(int(t['strictly_negative'])==1)
    cnt+=(detmax<0)
    lo,dl=ball(t['eig_lower']);hi,dh=ball(t['eig_upper'])
    # Loss from using the printed endpoint balls, certified after 1e-24 padding.
    assert (e-lo+dl+Fraction(1,10**24))**2*a[0]*c[0]>=b[1]**2
    assert (e-hi-dh-Fraction(1,10**24))**2*a[1]*c[1]<=b[0]**2
    if cl==('1','32','1','1e-8'):
        assert Fraction('-1.08825e-5')<lo-dl<hi+dh<Fraction('-1.08776e-5')
assert cnt==34
print('Separated pairs, rational determinant upper bounds negative',cnt,'of',len(table('resolved/cert')))
errors=[]
for t in table('resolved/gram'):
    x,y,z=map(D,key(t,'scaled_11 scaled_12 scaled_22'))
    lam=D(t['normalized_min'])
    assert min(x,y,z)>0
    errors.append(abs(lam-(1-y/(x*z).sqrt())))
    if D(t['offset'])==0 or D(t['eta'])==0:assert lam>=0
    if int(t['pole'])==0 and D(t['offset'])==0 and D(t['eta'])>0:
        # Verify the small correction by factoring out the leading atom in high precision
        T0=mp.mpf(t['T']);eta0=mp.mpf(t['eta'])
        with mp.workdps(72):
            rr=mp.sqrt(3)
            rem=lambda v:mp.log1p(2*mp.exp(-(rr-1)*v)/(3*rr))
            if T0>=40:
                bet=rem(T0+.5)-(rem(T0)+rem(T0+1))/2
                assert abs(mp.mpf(str(lam))/(-mp.expm1(bet))-1)<mp.mpf('5e-13')
assert max(errors)<D('2e-14')
info('Offset Gram matrices, recomputed directly from scaled entries',len(errors),max(errors))
# Independent Fourier computation from the Bessel expansion of cos(k cos(theta)).
# Integral over y=D/(2u). Harmonic cos^4 sin^4 has orders 0, +-4, +-8.
from scipy.special import jv
from math import cos
def coef00(j,x):
    w=sqrt(x/2.5)/8
    return ((35+6*cos(w)) if j==0 else 0)+8*jv(abs(j),w)
def amp88(x):
    return sum(a*coef00(8-j,x) for j,a in [(0,3/128),(-4,-1/64),(4,-1/64),(-8,1/256),(8,1/256)])
check8=quad(lambda v:amp88(v)*v**12*exp(-v-1.25/v),0,float('inf'),epsabs=1.e-9,epsrel=8.e-13)[0]*.8**13/(4*pi*pi*2**12)
assert check8>24.34
for t in table('resolved/angular_modes'):
    if int(t['mode'])==8:assert abs(check8-float(t['second_jet']))<3.e-12
print('Independent Bessel harmonic, derivative 8th mode',round(check8,12))
# Recheck the growth envelope in logarithmic coordinates, using endpoint
# differences in place of the main experiment's least squares fit.
for model,k,constant in [('III',4,0.018438166994528785),('IV',2,1/2560)]:
    seq=table('order/order')
    for t in seq:
        y,Dy,z,lz=map(float,[t['y']]+[t[model+n] for n in ['_log_value','_ratio','_loglog']])
        assert abs(log(Dy)-lz)<2.e-13 and abs(log(z)+k*y-lz)<2.e-13
    sub=seq[-17:]
    slope=log(float(sub[-1][model+'_log_value'])/float(sub[0][model+'_log_value']))/(float(sub[-1]['y'])-float(sub[0]['y']))
    assert abs(slope-k)<1.e-9 and abs(z/constant-1)<2.e-12
    print('Growth by endpoint differences',model,len(sub),round(slope,10))
for t in table('order/continuation'):
    a=mp.mpf(t['h'])
    loss=2*mp.atanh(mp.sqrt(a))/mp.acosh((5-a)/(1-a))
    assert abs(float(1-loss)-float(t['power']))<1e-14
# Square transfer. Independent Laurent multiplication for the differentiated
# massless Wick square, via ordinary rational coefficients, not angular FFT.
def multiply_fourier(a,b):
    d={}
    for m,r in a.items():
        for n,s in b.items():d[m+n]=d.get(m+n,0)+r*s
    return d
for t in table('square/modes'):
    d,j,m=map(int,key(t,'operator diagonal order'))
    c={0:1} if not d else {0:340992,4:138240,-4:138240,8:161280,-8:161280}
    # Square of side 2. Two edges at angle 0 mod pi/2, one diagonal
    # at angle pi/4 mod pi/2. Wick disconnected terms included.
    v=multiply_fourier(c,c).get(m,0)
    s=(-1)**(m//4)
    ref=Fraction(v)*s**j*(Fraction(2,2**(4+16*d))+Fraction(s,2**(6+24*d)))
    assert abs(float(ref)-float(t['coeff']))<1.e-55
for t in table('square/cuts'):
    x,r,z,s=map(D,key(t,'absolute first second square'))
    assert x<=r<=z<=s
for t in table('square/shifts'):
    x,r,z=map(D,key(t,'direct after_t after_x'))
    assert 0<x<=r<=z
for t in table('square/monotone'):
    x,r,z,s=map(float,key(t,'log_square log_rect21 log_rect23 log_upper'))
    assert s>=x>=r>=z
    init=next(l for l in table('square/monotone') if key(l,'operator diagonal')==key(t,'operator diagonal'))
    assert abs(s-float(init['log_upper'])-(4+16*int(t['operator']))*float(t['y']))<2.e-12
print('Two cuts and square Laurent coefficients',len(table('square/cuts')),len(table('square/modes')))
# Recompute all two-by-two signs from the stored ball endpoints over Q, and
# recheck every archived first crossing against the decimal scan.
def limits(s):
    mid,rad=ball(s)
    return mid-rad,mid+rad
pos=neg=0
for t in table('contrast/cert'):
    a,b,d,det=map(limits,key(t,'G11 G12 G22 det'))
    assert a[0]>0 and d[0]>0
    lo=a[0]*d[0]-max(abs(b[0]),abs(b[1]))**2
    hi=a[1]*d[1]-(min(abs(b[0]),abs(b[1]))**2 if b[0]*b[1]>0 else 0)
    assert max(lo,det[0])<=min(hi,det[1])
    if t['sign']=='1':
        assert lo>0;pos+=1
    else:
        assert hi<0;neg+=1
for t in table('contrast/smooth'):
    a,b,c=map(limits,key(t,'upper lower witness_upper'))
    assert a[1]-b[0]<0 and c[1]<0
scan={};first_times={};err=[]
for t in table('contrast/scan'):
    key0=key(t,'normal Z eta')
    w,a,v=map(D,key(t,'wick_corr perturbation normalized_min'))
    x=1-abs(w+D(t['eta'])*a)
    assert x*int(t['sign'])>0 and 0<w<1
    err.append(abs(x-v)/max(D(1),abs(v)))
    if x<0:first_times.setdefault(key0,t['T'])
    scan[key0+(t['T'],)]=v
assert max(err)<D('1.e-13') and len(first_times)==16
for t in table('contrast/first'):
    key0=key(t,'normal Z eta')
    assert first_times[key0]==t['T']
    assert limits(t['normalized_min'])[1]<0<limits(t['wick_min'])[0]
    assert abs(float(ball(t['normalized_min'])[0])-float(scan[key0+(t['T'],)]))<1e-14
print('Two lengths, sign certificates over rationals',pos,neg,'smooth tests',len(table('contrast/smooth')))
info('Two lengths, all normalized minima',len(err),max(err))


# Separate checks for the critical family. Combine shell terms in linear
# arithmetic at 55 digits and recompute the beta coefficient from moments.
errors=[]; onset={}
for row in table('critical/gram'):
    w1,w2,u1,u2,v=map(mp.exp,map(mp.mpf,key(row,'W1 W2 conn1 conn2 conn12')))
    score=1-v/mp.sqrt((w1+u1)*(w2+u2))
    errors.append(abs(score-mp.mpf(row['normalized_min']))/max(1,abs(score)))
    if score<0:onset.setdefault(key(row,'alpha diag pole'),row['N'])
assert max(errors)<mp.mpf('3e-11') and len(onset)==16
for row in table('critical/first'):
    assert onset[key(row,'alpha diag pole')]==row['first_N']
info('Critical two-shell Gram and crossings',len(errors),max(errors))
errors=[]
for row in table('critical/shrink'):
    z=mp.mpf('.5');u=mp.mpf(row['alpha'])
    from math import comb
    h=sum((-1)**k*comb(4,k)*mp.rf(z,k)/2**k for k in range(5))
    j=(mp.rf(z,2)/4)**2
    beta=mp.gamma(4+z-u)*mp.gamma(3-z+u)/mp.gamma(7)
    c=mp.pi**2*(h+j)*beta*2**(u-2)/(100*mp.gamma(z+2))
    errors.append(abs(c/mp.mpf(row['limit'])-1))
    if row['j']=='20':
        assert abs(c/mp.mpf(row['scaled'])-1)<mp.mpf('5e-10')
assert max(errors)<mp.mpf('5e-15')
info('Critical Gaussian profile beta constant',len(errors),max(errors))



# VII-IX. Recompute determinants at 65-place precision using serialized
# entries, without importing the shared quadrature module.
for name,cols in [('twins/gram','Q11 Q12 Q22'),('faces/gram','a b c'),
                  ('masked/probes','a b c'),('masked/eighth','a b c'),('masked/analytic','a b c')]:
    errors=[]
    for row in table(name):
        a0,b0,c0=map(D,key(row,cols))
        assert a0>0 and c0>0
        val=1-abs(b0)/(a0*c0).sqrt()
        errors.append(abs(val-D(row['normalized_min']))/max(1,abs(val)))
        if name=='masked/probes':assert val>D('.177')
        if name=='masked/eighth':assert val<0
    assert max(errors)<D('1.2e-14')
    info(name+' unit diagonal',len(errors),max(errors))
for row in table('twins/ratios'):
    x=Fraction(row['exact_corr4'])
    assert x>1 and abs(1-float(x)**.25-float(row['normalized_min']))<2e-14
for row in table('faces/bound'):
    assert Fraction(row['lower_squared'])==Fraction(5,4)*Fraction(row['polynomial'])>1
    x=Fraction(row['polynomial'])
    assert abs(1-sqrt(float(x)*exp(.25))-float(row['limit']))<5.e-15
def h4diag(x):return x**4*16*2**8/(x*x+4)**8
v=h4diag(Fraction(1))**2/(h4diag(Fraction(1,2))*h4diag(Fraction(3,2)))
assert v==Fraction(table('masked/limits')[-1]['corr_square'])>1
print('Rational sign tests VII-IX',len(table('twins/ratios')),len(table('faces/bound')),v)
errors=[];crossings={}
for row in table('masked/diagonal'):
    w,c,k,r=map(D,key(row,'wick connected kappa normalized'))
    z=1+k*c/w
    errors.append(abs(z-r)/max(abs(r),1))
    if z<0:crossings.setdefault(key(row,'Z normal kappa'),row['j'])
assert max(errors)<D('3e-15') and len(crossings)==16
for row in table('masked/detected'):
    assert crossings[key(row,'Z normal kappa')]==row['first_j']
info('Unequal distances and 16 onsets',len(errors),max(errors))
# A log-s integration of the limiting mixed-mass integral with shifted
# origin. A convergent numerical cross-check, not a certified truncation.
from scipy.special import k1
B=quad(lambda t:exp(10*t)*k1(exp(t))*k1(exp(2*t)),-14.,4.,
       epsabs=1.e-13,epsrel=1.e-13,points=[-3.,0.,1.,2.])[0]/(4*pi*pi)**2
errB=abs(B/load('results/masked/summary.json')['metrics']['mixed_constant']-1)
assert errB<2.e-13
info('Mixed-mass limiting constant, independent variable',1,errB)



# Exact interpolation in the angular step, independent rational evaluation.
coeff={}
for row in table('ward/coefficients'):
    j,p=map(int,key(row,'order power'))
    coeff.setdefault(j,{})[p]=Fraction(row['exact'])
for row in table('ward/interpolate'):
    j,a,freq=map(int,key(row,'order a frequency'))
    x=sum(t*freq**n for n,t in coeff[j].items())
    assert x==Fraction(row['value'])==(-1)**(j-a)
from math import comb,factorial
for row in table('ward/adjoint'):
    j,a,l=map(int,key(row,'order a ell'))
    r,x,y=map(Fraction,key(row,'scale direct moved'))
    # E[(t*r+i*x)^ell] in the Gaussian using the exponential generating
    # function; if j is odd insert t by differentiating its linear source.
    n=l//2
    val=r**j*(r**(j%2))*factorial(l)*((r**2-1)/2)**n/factorial(n)
    assert (l-j)%2==0 and val==x==y and val!=0
print('Angular interpolation, Gaussian generating function',len(table('ward/interpolate')),len(table('ward/adjoint')))
for row in table('ward/time'):
    u,v,w,m=map(D,key(row,'slice mass two_gaps one_gap'))
    assert close(u,v)<D('6e-15') and close(u*u,w)<D('4e-16') and w<=m
for row in table('ward/powers'):
    h,a,b,ell,e=map(int,key(row,'M a b ell exponent'))
    assert 8+2*(a+b)-ell==e==8+4*a-h and e<=4
print('Two-window bounds, jet exponents',len(table('ward/time')),len(table('ward/powers')))
for row in table('remote/frames'):
    n=sum(int(x)!=0 for x in key(row,'x0 x1 x2 x3'))
    assert int(row['found'])==int(n>=2)==int(int(row['admissible'])>0)
for row in table('remote/depth'):
    j=int(row['j'])
    assert Fraction(row['gap'])==Fraction(1,2**(j+1)) and Fraction(row['margin'])==Fraction(11,2**j)
for row in table('remote/tree'):
    assert float(row['log2_m'])>=2*2**(int(row['j'])//2)-1.e-10
    assert int(row['accepted'])==int(float(row['excess'])<=0)
for row in table('remote/young'):
    a0,b0,c0=map(D,key(row,'min_ratio max_ratio near_to_broad'))
    assert 0<=a0<=b0<=1 and 0<c0<1
print('Remote multiplier frames, stopping nodes, Young matrices',len(table('remote/frames')),len(table('remote/tree')),len(table('remote/young')))
# Direct integral of the spectral test via p=sinh(t) and modified Bessel K.
errs=[]
for row in table('remote/spectral'):
    j=int(row['j']); b=mp.mpf(row['b'])
    # int cosh^3 e^(-2b cosh) = (K3+3 K1)/4
    value=(mp.besselk(3,2*b)+3*mp.besselk(1,2*b))/(2*(1+j))
    if j<=256:
        value+=2*j**4*mp.quad(lambda z:mp.exp(-2*b*mp.sqrt(1+z*z)),[j,j+1])
    else:
        assert 2*j**4*mp.exp(-2*b*j)/value<mp.mpf('1e-45')
    errs.append(abs(value/mp.mpf(row['damped'])-1))
    assert value<mp.mpf(row['upper'])
assert max(errs)<2.e-14
info('Central momentum test via Bessel K',len(errs),max(errs))



# Tail controls. For alpha=1 both integrals have elementary moments.
for row in table('mark/density'):
    assert D(row['error'])<D('1e-12')
for row in table('mark/rare'):
    alpha,T,x=map(D,key(row,'alpha T triple'))
    if alpha==1:
        assert abs((1+1/T)*(1+1/T.ln())-x)<D('1.e-13')
    assert 0<D(row['CS_fraction'])<=D('1.000000000001')
print('Slow KL multiplier and rare-event checks',len(table('mark/density')),len(table('mark/rare')))
# Triangle identity: recompute from the coefficient expansion of
# int_0^B (f(V+a)-f(V)) f'(B+right-a) da.
# Use int a^i (B-a)^j da = i! j! B^(i+j+1)/(i+j+1)!.
pol={}
for d1,d2 in product([1,3],repeat=2):
    for i in range(1,d1+1):
        for j in range(d2):
            z=(d1-i,i+j+1,d2-1-j)
            pol[z]=pol.get(z,Fraction())+Fraction(comb(d1,i)*d2*comb(d2-1,j)*
                         factorial(i)*factorial(j),factorial(i+j+1))
assert pol=={tuple(map(int,key(row,'V B right'))):Fraction(row['coefficient']) for row in table('sharp/polynomial')}
assert [Fraction(row['minor']) for row in table('sharp/sylvester')]==[Fraction(7,5),Fraction(49,25),Fraction(7,500)]
for row in table('sharp/energy'):
    assert abs(D(row['direct'])-D(row['quotient']))<D('1.e-12')
print('Simplex coefficients, form kernel pairs',len(pol),len(table('sharp/energy')))
# Direct continuous integrals. B is the sign integrated over [0,h].
# E(B^2)/h^2 = 2 int_0^1 (1-u) K(hu) du.
def signvar(h):
    return quad(lambda u:2*(1-u)*(-float(mp.expm1(-h*u)))*exp(-h*u)/(h*u),
                0,1,epsabs=1.e-14,epsrel=1.e-13)[0]
errors=[]
for row in table('sharp/increments'):
    a,b,c,e,h=map(D,key(row,'B2_h2 triangle_h2 translation shift h'))
    errors.append(abs(float(a)-signvar(float(h))))
    assert abs(h*b-(c-e))<D('5.e-14')
assert max(errors)<3.e-13
info('Sharp increment variance, integrated covariance',len(errors),max(errors))
for row in table('sharp/nonGaussian'):
    u,v,k4=map(D,key(row,'variance fourth cumulant'))
    assert abs(v-3*u**2-k4)<D('1e-15') and k4<0
    if int(row['n'])>4: assert abs(float(u)-signvar(1.))<3.e-13



# Recompute the coefficients from enumerating permutations, and check
# central resolvents using an exact evolution for a single reset rate.
from itertools import permutations
from math import factorial
C={}
for row in table('median/words'):
    slots=list(map(int,row['slots']))
    coeff=0
    indexes=[0]+slots+[7]
    for perm in permutations(range(6)):
        if all(list(perm[l:r-1])==sorted(perm[l:r-1]) for l,r in zip(indexes,indexes[1:])):
            coeff+=1
    assert coeff==int(row['coefficient'])
    C[len(slots)]=C.get(len(slots),0)+coeff
assert C=={1:96,2:270,3:120}
# Conditional basis sigma^i v^j. Backward Markov generator acts by
# j sigma^(i+1) v^(j-1) - (3 i/2 + j) sigma^i v^j for alpha=1.
# Solve the transposed resolvent on expectations of this basis.
F=Fraction
def resol(v):
    w={}
    for i in range(7):
        for k in (0,1):
            w[i,k]= (2*v.get((i,k),0)+i*w.get((i-1,1-k),0))/(F(2+i)+F(3,2)*k)
    return w
u={}
for j in range(7):
    for k in (0,1):
        u[j,k]=(F(1-k) if j==0 else j*u[j-1,1-k]/(F(j)+F(3,2)*k))
for j in range(6):
    if j:u=resol(u)
    u={(i,k):u[i+1,k] for k in (0,1) for i in range(6)}
    if j==2:b=u[0,0]**2+F(4,7)*u[0,1]**2
fvals={r['word']:F(r['exact']) for r in table('median/fraction')}
assert u[0,0]==fvals['UUUUUU'] and b==fvals['VVVUUU']
assert len(table('median/resolvent'))==75
for row in table('median/resolvent'):
    u,b,c,d,f,h,s,a=map(D,key(row,'allU replaced long short allU_events replaced_events s D'))
    assert b<c<0 and abs(c+d-b)<D('2e-12')*abs(b) and close(u,f)<D('1e-12') and close(h,b)<D('1e-12')
    assert close((s*a)**6/720,u)<D('1e-12')
for row in table('median/cost'):
    a,b=map(D,key(row,'absolute upper')); assert 0<=a<=b
print('Sorted intervals, word costs, single-rate exact',len(table('median/resolvent')),len(table('median/cost')),fvals['UUUUUU'],fvals['VVVUUU'])
# Massless atom. Integration over radial k first with
# E(B^2)/h = (4h/sqrt(pi)) int r exp(-r^2) [ (x-1+exp(-x))/x^2 ] dr.
# Series at small x avoids a cancellation.
def massless(h):
    def m(u):
        if u<.01:return sum((-u)**j/factorial(j+2) for j in range(11))
        return (u+float(mp.expm1(-u)))/u**2
    return 4*h/sqrt(pi)*quad(lambda r:r*exp(-r*r)*m(h*r),0,15,epsabs=1.e-14,epsrel=1.e-13)[0]
test=[]
for row in table('infra/window'):
    x,y,g,h=map(D,key(row,'heat series gamma h'))
    assert close(x,y)<D('1e-12')
    if g==1:test.append(abs(massless(float(h))/float(x)-1))
assert len(test)==56 and max(test)<1.e-12
info('Massless atom via radial frequency integral',len(test),max(test))

# Recompute each column product in high precision using real lengths after
# cancelling one complex rotation.  For a reflected left point i and a
# right point j the relative angle is z + w, not z - w.
assert mp.mp.dps>=35
Fpts={}
for row in table('finite/points'):
    Fpts[int(row['batch']),int(row['pair'])]=[tuple(mp.mpf(row[c+str(j)]) for c in 'abuv') for j in [1,2]]
def sdist(x,y):
    return sum((u-v)**2 for u,v in zip(x,y))**(-mp.mpf(3)/2)
def gram4(P,T,delta):
    c=mp.cos(delta);s=mp.sin(delta)
    A,B=[(-a,b,u,v) for a,b,u,v in P]
    C,D1=[(c*a-s*b,c*b+s*a,u,v) for a,b,u,v in T]
    return sdist(A,B)*sdist(C,D1)+sdist(A,C)*sdist(B,D1)+sdist(A,D1)*sdist(B,C)
cf=[]
for row in table('finite/columns'):
    r=Fpts[int(row['batch']),int(row['pair'])]
    delta=mp.mpc('.006','.040')*int(row['asymmetric'])
    val=gram4(r,r,delta)
    for s in ['raw','recut']:
        cf.append(abs(mp.mpc(row[s+'_re'],row[s+'_im'])/val-1))
assert len(cf)==224 and max(cf)<mp.mpf('5e-13')
info('Two-column rotation against independent distance formula',len(cf),max(cf))
gf=[]
for j in range(7):
    M=mp.matrix(5,5)
    for i,k in product(range(5),repeat=2):M[i,k]=gram4(Fpts[j,i],Fpts[j,k],0)
    L=mp.diag([1/mp.sqrt(M[i,i]) for i in range(5)])
    v=mp.eigsy(L*M*L,eigvals_only=True)[0]
    assert v>0
    for row in table('finite/gram'):
        if int(row['batch'])==j:gf.append(abs(v-mp.mpf(row['min'])))
assert len(gf)==28 and max(gf)<mp.mpf('1.e-13')
info('Column eigenvalues in mpmath',len(gf),max(gf))
# Analytic enumeration independent of sign algorithm.  44 antipodal
# nonzero classes, one zero; at most one zero and no repeated class.
n=44
tot=2*n*(2*n-2)*(2*n-4)+3*2*n*(2*n-2)
assert tot==sum(int(r['distinct']) for r in table('pairs/triples'))==658416
W=[tuple(map(int,key(r,'w x y z'))) for r in table('pairs/vectors')]
def proj(A):return list(A)+[A[i]+e*A[j] for i in range(4) for j in range(i+1,4) for e in [-1,1]]
def splitted(A,B,C):
    q=[(a+b+c,a-b-c,-a+b-c,-a-b+c) for a,b,c in zip(*map(proj,[A,B,C]))]
    def split(t):
        i,j,k,l=t
        return min(i,j)>max(k,l) or min(k,l)>max(i,j)
    return any(split(t) for t in q)
cnt=[0]*4
for r in table('pairs/paths'):
    A,B,C=[W[int(r[x])] for x in 'abc']
    assert splitted(A,B,C)
    cat=3 if not any(B) or not any(C) else 0 if splitted(B,A,C) else 1 if splitted(B,[0]*4,C) else 2
    assert cat==int(r['route']) and int(r['min_integer_margin'])>=1
    cnt[cat]+=1
assert min(cnt)>0
print('Independent Q22 path classification',tot,cnt)

# Independent exact moments.  Expand powers of a two-sign sum before
# averaging. In each sign chain, only odd powers at each time survive
# as one sign. Pair consecutive ordered odd times.
from math import comb
@lru_cache(None)
def ex4(u,v,occ):
    table0={((),()):Fraction(1)}
    for site,power in occ:
        items=[sum((Fraction(comb(power,l),2**l) for l in range(j,power+1,2)),Fraction(0)) for j in [0,1]]
        table0={(s+((site,) if (power+j)%2 else ()),t+((site,) if j else ())):c*items[j]
                for (s,t),c in table0.items() for j in [0,1]}
    def pairpower(l,z):
        if len(l)%2:return 0
        return z**sum(j-i for i,j in zip(l[::2],l[1::2]))
    return sum(c*pairpower(s,u)*pairpower(t,v) for (s,t),c in table0.items())
tests=[(1,1,1,1,1),(1,-1,1,-1,1),(1,0,-2,0,1),(1,-4,6,-4,1),(3,2,-1,-1,2)]
def cross4(r,legs):
    L,p,k=map(int,key(r,'L p profile'));scores=tests[k]
    u,v=map(Fraction,key(r,'u v'));z=Fraction(0)
    for i,j in product(range(-2,3),repeat=2):
        h={}
        for t in [i,j]+[x for x,b in zip([L,2*i-L,2*j-L],legs) for _ in range(p*b)]:
            h[t]=h.get(t,0)+1
        z+=scores[i+2]*scores[j+2]*ex4(u,v,tuple(sorted(h.items())))
    return z
for row in table('vieta/identity'):
    a,b,c,d,e,f=map(Fraction,key(row,'xx xy2 aa bb xya xb'))
    assert b==e-f and b==cross4(row,(2,0,0)) and d==cross4(row,(2,1,1)) and f==cross4(row,(1,0,1))
    assert c==b+2*f+cross4(row,(0,1,1))
    assert e*e<=b*c and f*f<=a*d
for row in table('vieta/kernel'):
    assert 0<Fraction(row['mass'])<=Fraction(row['upper'])
s0=[]
for row in table('vieta/centers'):
    r,c=map(mp.mpf,key(row,'r c'))
    assert abs(mp.mpf(row['diff']))<=8*r*c+mp.mpf('3e-15')*r
    if not c:
        # integral exp(-|t-u|) on (0,r) x (0,1).
        truth=4*(2*r+mp.expm1(-r)-mp.exp(-1)*mp.expm1(r))
        s0.append(abs(mp.mpf(row['integral'])/truth-1))
assert len(s0)==12 and max(s0)<1.e-13
print('Two-sign word expansion and Young bound',len(table('vieta/identity')),len(table('vieta/kernel')))
info('Cross intervals against exact zero-center integral',len(s0),max(s0))

# Formal all-order RP source. Use the energy variable E=m+x/r with
# independent adaptive integration. The angular fourth and eighth
# moments are rational moments of the uniform two-sphere.
import math
def odfac(n):
    return math.prod(range(1,n+1,2))
def ang0(p):
    n=sum(p)
    return math.prod(odfac(2*j-1) for j in p)/odfac(2*n+1)
def measuresource(normal):
    if normal==0:
        terms={(0,0,0):(.5,2.,1.),(2,0,0):(0,0,1),(0,2,0):(0,0,1),(0,0,2):(0,0,1)}
    else:
        terms={(0,0,0):(0.,1.,.5),(1,0,0):(0,-3,-3),(2,0,0):(0,0,.5),
               (0,2,0):(0,0,1),(0,0,2):(0,0,1)}
    a=[sum(ang0(p)*v[j] for p,v in terms.items()) for j in range(3)]
    b=[sum(ang0(tuple(x+y for x,y in zip(p,q)))*v[k]*u[j-k]
       for p,v in terms.items() for q,u in terms.items() for k in range(3) if 0<=j-k<=2) for j in range(5)]
    return a,b
@lru_cache(None)
def shape4(m,x):
    return 4*pi*pi/m*quad(lambda r:r*r*exp(x*(1-1/(1-(r/.7)**2)))*i1(m*r),
        0.,.7,epsabs=1.e-16,epsrel=1.e-12)[0]
@lru_cache(None)
def energysource(lam,j):
    m=sqrt(lam)
    return quad(lambda t:(t*(m+.25*t))**(j+.5)*exp(-2*m-t)/(8*pi**2),0.,float('inf'),
                epsabs=1.e-17,epsrel=2.e-12,limit=150)[0]
def os_integral(normal):
    a,b=measuresource(normal)
    def func(lam,i):
        m=sqrt(lam);t=lam-4;h=(1+6*t*(t-1)) if lam!=1 else 0
        weights=[[1.],a,b][i]
        return shape4(m,1)**(2-i)*(h*shape4(m,3))**i*sum(
              w*energysource(lam,j)*lam**(2*i-j) for j,w in enumerate(weights))
    return [func(1.,i)+.4*quad(lambda l:func(l,i),4.,5.,epsabs=4.e-17,epsrel=1.e-10)[0] for i in range(3)]
srcK={tuple(map(int,key(r,'level normal'))):tuple(map(mp.mpf,key(r,'a B P U'))) for r in table('source/kernel')}
es=[]
for n in range(2):
    for i,(x,y) in enumerate(zip(os_integral(n),srcK[0,n][1:])):
        es.append(abs(x-y) if not y else abs(x/y-1))
assert max(es)<2.e-9
info('Nonlinear sources, E-space independent coefficients',len(es),max(es))
# The balanced moment integral int h(l) l^2 = 1/75.  Compute the small-ball
# limit via the massless expansion and the unscaled radial moments of f^j.
def coeff4(j,l):
    return 2*pi*pi/(4**l*math.factorial(l)*math.factorial(l+1))*quad(
      lambda r:r**(3+2*l)*exp(j*(1-1/(1-(r/.7)**2))),0,.7,epsabs=2.e-16,epsrel=5.e-13)[0]
prod4=[sum(coeff4(1,k)*coeff4(3,l-k) for k in range(l+1)) for l in range(3)]
Psmall=3*(prod4[2]-.25*prod4[1]+prod4[0]/24)/(4*pi**2*75)
assert Psmall>0
es=[abs(srcK[16,0][2]*2**96/Psmall-1)]
assert es[0]<2.e-7
info('Nonlinear sources, small-ball P coefficient',len(es),es[0])
# Match every printed eigenvalue via two analytic blocks and the ordinary
# diagonal via an expansion of the formal moments.
res=[]
for r in table('source/gram'):
    l,n,w,j=map(int,key(r,'level normal complete degree'))
    _,b,p,u=srcK[l,n]
    k=mp.mpf(r['k'])
    odd=6*k*p/mp.sqrt(b*(6*b**3+36*k**2*w*u))
    even=48*b*k*p/mp.sqrt(2*b**2*(24*b**4+576*k**2*(w*b*u+p**2)))
    val=max(abs(odd) if j>=3 else 0,abs(even) if j>=4 else 0)
    res.append(abs(1-val-mp.mpf(r['min']))/(1+val))
    if w==1:assert val<1
for r in table('source/ordinary'):
    l,n=map(int,key(r,'level normal'))
    a,b,p,u=srcK[l,n]
    k,z=map(mp.mpf,key(r,'k sign'))
    value=2*3*a**2+8*z*(3*a*b+6*k*p)+6*(a*a+2*b*b)
    res.append(abs(value-mp.mpf(r['moment4']))/(a*a+abs(k*p)))
assert max(res)<2.e-13
info('Ordinary fourth moments and RP compressions reassembled',len(res),max(res))

# 2+2 contact at the intersection of the two time axes.
# Verify every spectral bracket using rational Schur elimination of
# archived integer centers. Arb integrals are done in project.py itself.
mat0=[[None]*8 for _ in range(8)]
for r in table('project/integer'):
    i,j,e,c=map(int,key(r,'i j exponent center'))
    assert e==120
    mat0[i][j]=c
    # Recorded upper bound in Arb's bracket string.
    assert abs(float(r['arb_err'].strip('[]').split()[0]))<.501
assert all(mat0[i][j]==mat0[j][i] for i,j in product(range(8),repeat=2))
assert len(table('project/pivots'))==40
piv0={}
for r in table('project/pivots'):
    n,x,y,b,m,sgn,digs=map(int,key(r,'size theta exp perturb block sign digits'))
    if (n,b) not in piv0:
        assert b in [-16,16] and 0<x<10**y
        piv0[n,b]=Fraction(x,10**y)
    assert piv0[n,b]==Fraction(x,10**y)
    h=[[Fraction((mat0[i][j]+b*(i==j))*10**y-x*(i==j)*mat0[i][j]) for j in range(m)] for i in range(m)]
    det=1
    for i in range(m):
        diag=h[i][i];det*=diag
        if i+1<m:assert diag>0
        for j in range(i+1,m):
            z=h[j][i]/diag
            for k in range(i+1,m):h[j][k]-=z*h[i][k]
    assert det.denominator==1 and len(str(abs(det.numerator)))==digs
    assert sgn*det>0 and sgn==(-1 if b==16 and n==m else 1)
for r in table('project/shells'):
    n=int(r['size'])
    assert 0<piv0[n,-16]<Fraction(r['min_mp'])<piv0[n,16]
    assert piv0[n,16]/piv0[n,-16]<Fraction(1000000001,1000000000)
print('Schur sign checks from Arb integer enclosures',len(table('project/pivots')),'lower/upper 8',
      str(piv0[8,-16]),str(piv0[8,16]))
# Check the reported high-precision eigenvalue independently from 68-digit entries.
e0=mp.mp.dps
mp.mp.dps=90
h=mp.matrix(8,8)
for r in table('project/entries'):
    i,j=map(int,key(r,'i j'))
    h[i,j]=mp.mpf(r['high'])
errs=[]
for r in table('project/shells'):
    n=int(r['size'])
    L=mp.diag([1/mp.sqrt(h[j,j]) for j in range(n)])
    val=mp.eigsy(L*h[:n,:n]*L,eigvals_only=True)[0]
    errs.append(abs(val/mp.mpf(r['min_mp'])-1))
assert max(errs)<mp.mpf('1e-18')
info('Riesz positive shell eigenvalues',len(errs),max(errs))
mp.mp.dps=e0
L=1.5*mp.beta(mp.mpf('1.5'),mp.mpf('.25'))
b0=mp.quad(lambda z:z*(1-3*z/4+z**3/16)*((6-z)**(-mp.mpf('1.5'))-(6+z)**(-mp.mpf('1.5')))/6,[0,2])
extra=40*b0/(4*mp.pi/3)**2
for r in table('project/remove'):
    assert abs(mp.mpf(r['residual'])/extra-1)<1.e-13
    assert abs(mp.mpf(r['limit'])/(16*L*L)-1)<1.e-13
    assert mp.mpf(r['cut2'])<=mp.mpf(r['full_cut'])<=mp.mpf(r['projected2'])
print('Projection contact coefficient and norm limits',len(table('project/remove')),mp.nstr(extra,12))

# Separate one-test check. Integrate the first moments in z directly.
jerr=[]
for row in table("cyclic/moments"):
    p=int(row['p'])
    assert 0<mp.mpf(row['lower'])<mp.mpf(row['norm'])<mp.mpf(row['upper'])
    if p<=64:
        z=mp.quad(lambda x:mp.power(x*mp.log(mp.e+x),p)*mp.exp(-x),[0,p,3*p,8*p,mp.inf])
        jerr.append(abs(mp.root(z,p)/mp.mpf(row['norm'])-1))
assert max(jerr)<1.e-14
info("cyclic smearing direct norms",len(jerr),max(jerr))
# q=(8,8,8,8), normal e0. Retain through k=80 and use high precision.
jerr=[]
for row in table("cyclic/inverse"):
    j=int(row['j'])
    if int(row['normal']) or j<8:continue
    q=mp.mpf(8)
    z=1+q*mp.j
    d=mp.mpf(4)**(-j)
    f=1-mp.expm1(-mp.j*q*d)/d
    b=(f/z*(-mp.expm1(-3*j*z)))**j
    for k in range(j+1,81):
        a=mp.mpf(2)**(-k)
        b*=mp.expm1(-a*z)/(mp.expm1(-a)*z)
    jerr.append(abs(abs(b**4-1)-mp.mpf(row["raw"])))
assert max(jerr)<4.e-14
info("one-sided inversion maximum in sampled e0 directions",len(jerr),max(jerr))


# Padé rows from spatial differentiation and a dense change of basis for the optimum.
import numpy as np
from scipy.special import eval_legendre, kv, kve, roots_legendre
from math import comb
Drows=table('degree/all')
DErr=[]; OptErr=[]; Unstable=[]
for L0 in (4,10,20,40,64,100,160):
    rows=[r for r in Drows if float(r['distance'])==L0]
    nmax=len(rows)-1
    sy,sw=roots_legendre(120)
    lam=4.5+.5*sy
    u=np.sqrt(lam)
    f=np.array([frm(float(j)) for j in u])
    # Weight exp(2R) Q11, in the ordinary Legendre basis.
    dw=.2*sw*(lam-1)**2*f*f*(u/(4*np.pi**2*L0))*kve(1,u*L0)*np.exp(-L0*(u-2))
    pol=eval_legendre(np.arange(nmax+1)[:,None],sy[None,:])
    K64=(pol*dw).dot(pol.T)
    # Direct inversion in the unweighted basis is ill conditioned at R=160.
    # Form K at 55 decimal digits from the weighted nodes, never from rounded matrix entries.
    P=mp.matrix(nmax+1,len(sy))
    for c,(x,w) in enumerate(zip(sy,dw)):
        x=mp.mpf(str(x)); w=mp.sqrt(mp.mpf(str(w)))
        a0,b0=mp.mpf(0),w
        for h in range(nmax+1):
            P[h,c]=b0
            a0,b0=b0,((2*h+1)*x*b0-h*a0)/(h+1)
    K=P*P.T
    vp=[]
    for j,r in enumerate(rows):
        if L0 in [4,10] and j<=12:
            z=next(t for t in table('pade/filtered') if int(t['N'])==j and float(t['distance'])==L0)
            DErr.extend([abs(log(abs(float(z[aa])))-float(r[bb])) for aa,bb in [
                ('Q11','logQ11_P'),('Q13','logabsQ13_P'),('Q33','logQ33')]])
            u0=log(abs(float(z['Q13'])))+log(comb(2*j,j))
        else:
            u0=float(r['logabsQ13_P'])+log(comb(2*j,j))
        vp.append(u0)
        if j>0 and j%4!=0 and j!=nmax:continue
        vec=mp.matrix([mp.exp(a-vp[-1]) for a in vp])
        v=mp.fdot(vec,mp.lu_solve(K[:j+1,:j+1],vec))
        assert v>0
        val=float(mp.log(v))+2*vp[-1]+2*L0-float(r['logQ33'])
        OptErr.append(abs(val-float(r['logR_O'])))
        if L0==160:
            # An intentionally ill-conditioned direct float64 solve. No sign claim uses it.
            try:
                vec64=np.exp(np.array(vp)-vp[-1])
                a64=vec64.dot(np.linalg.solve(K64[:j+1,:j+1],vec64))
                if a64>0:Unstable.append((j,abs(log(a64)-float(mp.log(v)))))
            except np.linalg.LinAlgError:pass
assert max(DErr)<2.e-10 and max(OptErr)<2.e-7
info("implicit Padé filter compared with differentiated radial kernel",len(DErr),max(DErr))
info("dense Gram, unweighted Legendre basis",len(OptErr),max(OptErr))
print("R=160 deliberately ill-conditioned float64 control",max(Unstable,key=lambda x:x[1],default=None))
# Compare integer crossings and the actual 2x2 signs at both adjacent integers.
for s in table("degree/critical"):
    field=['logR_P','logR_O'][int(s['kind'])]
    L0=int(s['distance'])
    rr=[r for r in Drows if float(r["distance"])==L0]
    j=next(i for i,r in enumerate(rr) if float(r[field])>0)
    assert j==int(s['first'])
    for a in table("degree/gram"):
        if (a['kind'],a['distance'])!=(s['kind'],s['distance']): continue
        jj=int(a['N']); cr=mp.exp(mp.mpf(rr[jj][field])/2)
        assert jj in (j-1,j)
        assert abs(1-cr-mp.mpf(a['min_ev']))<mp.mpf('2.e-13') and (jj==j)==(cr>1)
print('Adjacent-degree Gram checks',len(table("degree/gram")))
# Harmonic extension by its Taylor coefficients (binomial + cosine).
z0=9-mp.sqrt(80); S=mp.mpf(0); T=mp.mpf(0)
for m in range(52):
    a=3/mp.sqrt(2)*mp.binomial(mp.mpf('.5'),m)/mp.mpf(18)**m
    for j in range(m//2+1):
        k=m-2*j
        c=mp.binomial(m,j)*(1+(k>0))*a
        S+=c*z0**k; T+=k*c*z0**(k-1)
t=table("degree/constants")[0]
err=max(abs(S-mp.mpf(t['H'])),abs(T-mp.mpf(t['Hprime'])))
assert err<mp.mpf('5e-14')
info("binomial evaluation, harmonic function and derivative",2,err)


print('PASS. Numerical checks of finite data, no interval certificate for quadrature.')

