"""Exact combinatorial and numerical tests for the angular continuation argument.
The frequency examples test implications for modes, not the existence of Schwinger functions.
"""
from bench import *
from fractions import Fraction as Q
from itertools import combinations,product
from math import pi
from scipy.special import kv
R=Run('N4-tube',614411)
# Normalized strip parameters and remaining measurable gap. Positive t means ordered.
grid=[]
for theta in np.linspace(-1.43,1.43,11):
    for y in (0.,.2,.7,1.,2.,3.,5.,7.,9.,11.,13.):
        z=theta+1j*y
        # stable formulas: Re w = atanh(sin(theta)/cosh(y)),
        # Im w = atan2(sinh(y), cos(theta)).
        w=np.arctanh(np.sin(theta)/np.cosh(y))+1j*np.arctan2(np.sinh(y),np.cos(theta))
        t,x=1/np.cosh(w),np.tanh(w)
        d=np.cos(w.imag)/(np.cosh(w.real)+abs(np.sin(w.imag)))
        a=np.cos(theta)*np.exp(-y)
        grid.append([theta,y,w.real,w.imag,t.real,x.imag,a,d,abs(d/a-1),abs(t/np.cos(z)-1),abs(x-np.sin(z))/max(abs(x),1)])
R.save('chart','theta y u v real_t imaginary_x expected_margin margin rel_error error_t error_x',grid)
R.check('strip_constraint',all(0<=v[3]<pi/2 and v[7]>0 for v in grid))
R.check('chart_identity',R.metric('long_chart_relative',max(max(v[-3:]) for v in grid))<2.e-8)
top=[];width=[]
for k in range(2,17,2):
    h=k//2
    b=Q(1,k)
    for j in range(24):
        x=[Q(1)]*h+[b]*h
        y=x[::-1];bn=(1+b)/2
        assert all((a+c)/2==bn for a,c in zip(x,y))
        width.append([k,j+1,str(b),str(bn),float(1-bn),2*h,2*(h-1)])
        b=bn
    for a in (.0,.75,1.48):
        for y in (1.,2.,3.,4.,5.,6.,8.,10.,12.):
            c=2*np.arctan2(np.sinh(y),np.cos(a))/pi
            j=0
            while float(1-(Q(1)-Q(1,k))/2**j)<=c:j+=1
            top.append([k,a,y,c,j,2**j])
R.save('doubling','k step before after missing replicate_high replicate_low',width)
R.save('depth','k theta y fraction steps upper_multiplier',top)
R.check('exact_widths',all(Q(t[3])==1-(1-Q(1,t[0]))/2**t[1] for t in width))
R.check('binary_cover',all(1-(1-1/t[0])*2**(-t[4])>t[3] for t in top))
# An actual sequence of cuts in q gaps, with inactive real parameters retained in the duplication.
# For k=2 the worst remaining number of gaps in the two branches satisfies
# q_next=max(2*(q-i)+1, 2*(j-1)+1) for active positions i<j (1-based).
# Keep a Pareto frontier for active positions via the reflected positions.
def children(q,i,j):
    return [(2*(q-i)+1,q-j+1,q-2*i+j+1),
            (2*(j-1)+1,i,2*j-i)]
fr=[(3,1,3)]
trees=[]
for k in range(17):
    assert all(1<=i<j<=q for q,i,j in fr)
    trees.append([k,len(fr),min(q+1 for q,i,j in fr),max(q+1 for q,i,j in fr),4*2**k])
    fr=list({v for a in fr for v in children(*a)})
R.save('tree','depth configurations min_points max_points upper',trees)
R.check('max_tree',all(t[3]<=t[4] for t in trees))
# Use an actual continuous Gaussian Schwinger function at non-collinear positions.
# Reconstruct with both orderings and the cosh-sinh formula at *complex* angles.
P=np.array([[0.,0.,0.,0.],[.35,.78,-.2,.4],[1.03,-.44,.07,1.1],[1.29,.31,-.8,-.4]])
from scipy.special import roots_legendre
q,w=roots_legendre(30);mu=np.sqrt(np.r_[1.,4.5+.5*q]);weights=np.r_[1.,.2*w]
def wick(points):
    def g(i,j):
        z=points[i]-points[j];r=np.sqrt(np.sum(z*z))
        return np.dot(weights,mu*kv(1,mu*r))/(4*pi*pi*r)
    return g(0,1)*g(2,3)+g(0,2)*g(1,3)+g(0,3)*g(1,2)
Z=wick(P);charts=[];samples=[]
for y in (0.,.5,1.5,2.,3.,4.,5.,6.):
    vals=[];worst=1.e8
    for j,theta in enumerate(np.arange(256)*pi/128):
        z=theta+1j*y
        v=P.astype(complex)
        v[:,0]=np.cos(z)*P[:,0]-np.sin(z)*P[:,1]
        v[:,1]=np.sin(z)*P[:,0]+np.cos(z)*P[:,1]
        vals.append(wick(v)/Z)
        margins=[np.min(np.diff(np.sort(np.cos(theta-ph)*P[:,0]-np.sin(theta-ph)*P[:,1])))
                 for ph in [0.,pi/4,pi/2,3*pi/4]]
        worst=min(worst,max(margins))
        if not y:samples.append([theta,*margins,int(np.argmax(margins))])
    c=np.fft.fft(vals)/len(vals)
    charts.append([y,worst,max(abs(np.array(vals)-1)),abs(c[0]-1),abs(c[-4]),abs(c[-8]),abs(c[-8])*np.exp(-8*y)])
R.save('wick','y worst_available_gap relative constant mode4 mode8 rescaled8',charts)
R.save('cover','theta gap0 gap45 gap90 gap135 best',samples)
R.check('joint_rotation',R.metric('wick_complex_error',max(t[2] for t in charts))<2.e-9)
R.check('four_chart_cover',min(t[1] for t in charts)>0.02)
R.done()

