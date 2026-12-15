"""Spacetime support cross-check for Dirac, Weyl, Proca and Maxwell in 3+1.
Compare a differentiated position-space fundamental solution against direct
Fourier radial and angular moment integration. No finite-difference stencil."""
from bench import *
from scipy.special import roots_legendre,jv,spherical_jn
from scipy.interpolate import BSpline
from scipy.integrate import quad_vec
power=12
radius=0.32
h=radius/power
spline=BSpline.basis_element(np.arange(power+1),extrapolate=False)
sp=[spline.derivative(j) for j in range(3)]
def b(s,j=0):
    if abs(s)>=radius: return 0.
    return float(sp[j]((s+radius)/(2*h)))/(2*h)**(1+j)
def wave_space(m,t,d):
    """Return G, G_t, G_d, G_dd using the shell and interior tail separately."""
    def angular(r):
        f=(b(r-d)-b(r+d))/(4*np.pi*d)
        fp=(-b(r-d,1)-b(r+d,1))/(4*np.pi*d)-f/d
        fpp=(b(r-d,2)-b(r+d,2))/(4*np.pi*d)-2*fp/d
        return np.array([f,fp,fpp])
    f=angular(t)
    dt=(b(t-d,1)-b(t+d,1))/(4*np.pi*d)-m*m*t*f[0]/2
    shell=np.array([f[0],dt,f[1],f[2]])
    if m==0 or d>=radius+t:
        return shell,0.
    def inside(r):
        z=m*np.sqrt(max(t*t-r*r,0.))
        u=.5 if z==0 else jv(1,z)/z
        v=.125 if z==0 else jv(2,z)/(z*z)
        s,sd,sdd=angular(r)
        return -m*m*r*np.array([s*u,-m*m*t*v*s,sd*u,sdd*u])
    knots=sorted({r+2*j*h for j in range(-power//2,power//2+1) for r in [-d,d]
                       if 0<r+2*j*h<t})
    tail,estimate=quad_vec(inside,0,t,epsabs=3e-12,epsrel=4e-13,points=knots)
    return shell+tail,float(estimate)

def components(m,t,d):
    (g,gt,gd,gdd),est=wave_space(m,t,d)
    # d points along space axis 3. Normalized Proca variable is m A.
    # Dirac CAR: I*G_t - i gamma0*m*G -i gamma3 gamma0*G_d.
    # Right Weyl CAR (m=0): G_t I + sigma3 G_d.
    x={'Dirac_I':gt,'Dirac_mass':m*g,'Dirac_grad':gd,
       'mA_33':m*m*g-gdd,'mA_11':m*m*g-gd/d,
       'F12':-2*gd/d,'F13':-gdd-gd/d,
       'E3':m*m*g-2*gd/d,'E1':m*m*g-gdd-gd/d}
    if m==0:x.update(Weyl_up=gt+gd,Weyl_down=gt-gd)
    return x,est
def momentum(m,t,d,cutoff,order):
    z,w=roots_legendre(order)
    k=(np.arange(0.,cutoff,2.)[:,None]+1+z).ravel()
    E=np.hypot(k,m)
    s=np.sin(E*t)/E
    c=np.cos(E*t)
    # angular means of 1, -i cos(theta), cos^2(theta) and a transverse
    # direction cosine squared. Fourier phase exp(i k d cos(theta)).
    j0,j1,j2=(spherical_jn(l,k*d) for l in [0,1,2])
    longitudinal=k*k*(j0-2*j2)/3
    transverse=k*k*(j0+j2)/3
    integ=np.tile(w,cutoff//2)*k*k*np.sinc(k*h/np.pi)**power/(2*np.pi**2)
    # Independent momentum expressions, in particular E3, E1 use E^2 at the pole.
    terms={'Dirac_I':c*j0,'Dirac_mass':m*s*j0,'Dirac_grad':-k*s*j1,
       'mA_33':s*(longitudinal+m*m*j0),'mA_11':s*(transverse+m*m*j0),
       'F12':s*(2*transverse),'F13':s*(longitudinal+transverse),
       'E3':s*(E*E*j0-longitudinal),'E1':s*(E*E*j0-transverse)}
    if m==0:terms.update(Weyl_up=c*j0-k*s*j1,Weyl_down=c*j0+k*s*j1)
    return {name:float(np.sum(v*integ)) for name,v in terms.items()}
def cone(run):
    rows=[]
    for m in [0.,.4,1.8]:
        for d in [.2,.47,.78,1.,1.09,1.26,1.33,1.42,1.70]:
            exact,est=components(m,1.,d)
            for cut,order in [(240,16),(480,24),(960,32),(1920,40)]:
                M=momentum(m,1,d,cut,order)
                for name,y in exact.items():
                    rows.append((name,m,d,cut,order,y,M[name],abs(y-M[name]),est))
    run.save("causal_components","coefficient mass d cutoff nodes position momentum abs_difference position_est",rows)
    fine=[x for x in rows if x[3]==1920]
    run.check("matrix_components_both_spaces",
              run.metric("max_diff_real_time",max(x[7] for x in fine))<2e-10)
    run.check("outside_support",
              run.metric("exterior_leak",max(abs(x[6]) for x in fine if x[2]>1.32))<2e-11 and
              all(x[5]==0. for x in fine if x[2]>1.32))
    run.check("massless_Huygens_and_massive_tail",
              max(abs(x[6]) for x in fine if x[1]==0. and x[2]<.68)<2e-11 and
              min(max(abs(x[5]) for x in fine if x[1]==1.8 and x[2]<.68 and x[0]==name)
                  for name in ['Dirac_grad','Dirac_I','mA_33','F12','E1'])>1.e-3)
    run.check("nonzero_wavefront_every_channel",
              min(max(abs(x[5]) for x in fine if x[0]==name and .68<x[2]<1.32)
                  for name in set(x[0] for x in fine))>.01)
    rows=[]
    # Weyl speed c at physical time 1 has identical kernel at time c.
    for c in [1.,1.7]:
        for d in [1.4,1.6,1.7,1.8,2.04]:
            p,_=components(0.,c,d);q=momentum(0.,c,d,1920,40)
            for name in ['Weyl_up','Weyl_down']:
                rows.append((name,c,d,p[name],q[name],abs(p[name]-q[name])))
    run.save("speed_control","component speed d position momentum abs_difference",rows)
    run.check("positive_one_axis_is_not_a_common_unit_cone",max(abs(x[4]) for x in rows if x[1]==1.)<2e-12
              and run.metric('speed17_signal',max(abs(x[4]) for x in rows if x[2]==1.7 and x[1]>1))>.1
              and max(x[-1] for x in rows)<2e-10)
if __name__=='__main__':
    run=Run('6C-real-time',614007)
    cone(run);run.done()

