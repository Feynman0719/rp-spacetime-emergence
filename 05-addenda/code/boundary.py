"""One-sided tests of N4 (1.157) for a logarithmic KL covariance and formal sources."""
from math import pi
import numpy as np
from scipy.fft import rfft, rfftfreq
from scipy.special import roots_legendre
from scipy.integrate import cumulative_simpson, quad
from scipy.interpolate import CubicSpline

COUPLING = 180.
ATOMS = [(1,1),(2,-2),(3,1)]


def bump(x):
    return np.exp(1 - 1/np.maximum(1-x*x,1e-12))


def time_profile(eps, steps, period):
    # w=1 for |t|<=1 and 0 for |t|>=2. Convolve its right half with eta.
    dt = eps/steps
    t = np.arange(round(period/dt))*dt
    mesh = np.linspace(-1,1,8193)
    cdf = cumulative_simpson(bump(mesh),x=mesh,initial=0)
    smooth = CubicSpline(mesh,cdf/cdf[-1])
    count = int(np.ceil((2+3*eps)/dt))+1
    u = t[:count]-2*eps
    pulse = smooth(np.clip(u/eps,-1,1))
    edge = u>1-eps
    x,w = roots_legendre(96)
    weights = w*bump(x)
    argument = 3-2*(u[edge,None]-eps*x)
    pulse[edge] = np.einsum("ij,j->i",smooth(np.clip(argument,-1,1)),weights/weights.sum())
    pulse[0] = 0.
    f = np.zeros_like(t)
    f[:count] = pulse
    # rfft coefficients use exp(-i omega t).
    omega = 2*pi*rfftfreq(len(t),dt)
    first, third = rfft(f)*dt, rfft(f**3)*dt
    freq_weights = np.full_like(omega,2/period)
    freq_weights[[0,-1]] *= .5
    return t[:count], pulse, omega, first, third, freq_weights


def spatial(order):
    nodes,w = roots_legendre(order)
    r = 1.5*(1+nodes)
    limit = 30 if order < 140 else 48
    k = limit/2*(1+nodes)
    f = bump(r/3)
    f /= np.sqrt(4*pi*1.5*np.sum(w*r*r*f*f))
    def radial(power):
        kernel = np.sinc(np.outer(k,r)/pi)
        return 4*pi*1.5*np.einsum("ij,j->i",kernel,w*r*r*f**power)
    return k,limit/2*w*k*k/(2*pi*pi),radial(1),radial(3)


def harmonic(z,q):
    # z=p0^2, q=|p_space|^2. Average over the spatial unit sphere.
    mean = .5*z*z-z*q+.1*q*q
    second = mean**2+(41/105-9/25)*q**4
    return mean,second


def ordinary_kernels(freq, spatial_data):
    k,weight,a,b = spatial_data
    q = k*k
    parts = []
    for omega in np.array_split(freq,1+len(freq)//512):
        z = omega[:,None]**2
        s = z+q
        h,h2 = harmonic(z,q)
        # 1/log(2+s) already includes the unit pole at lambda=1.
        covariance = 1/np.log(2+s)+1/(s+2)+1/(s+3)
        fourth = 2*h/((s+1)*(s+2)*(s+3))
        sixth = h2*(1/(s+1)+4/(s+2)+1/(s+3))
        local = 1.5*(z**3+3*q**3/7)
        # Average of sum_{i!=j} p_i^4 p_j^2.
        correction = z*z*q+.6*z*q*q+(.6-3/7)*q**3
        values = [covariance*(weight*a*a),fourth*(weight*a*b),
                  sixth*(weight*b*b),(sixth-local+24*correction)*(weight*b*b)]
        parts.append(np.array([np.sum(val,axis=1) for val in values]))
    return np.concatenate(parts,axis=1)


def reflected_atoms(t,pulse,spatial_data,delay=0.):
    k,weight,a,b = spatial_data
    norm = cross = cubic = 0.
    for lam,residue in ATOMS:
        energy = np.sqrt(k*k+lam)
        laplace = np.exp(-np.outer(energy,t))
        first = a*t[1]*np.einsum("ij,j->i",laplace,pulse)
        third = b*t[1]*np.einsum("ij,j->i",laplace,pulse**3)
        h,h2 = harmonic(-energy**2,k*k)
        measure = weight*np.exp(-delay*energy)/(2*energy)
        norm += np.sum(measure*first**2)
        cross += residue*np.sum(measure*h*first*third)
        cubic += residue**2*np.sum(measure*h2*third**2)
    return norm,cross,cubic


def scan(steps,period,order):
    joint = []
    space = spatial(order)
    rows = []
    for level in range(3,9):
        eps = 2.**(-level)
        t,f,omega,one,three,w = time_profile(eps,steps,period)
        # Above fixed scaled frequency the smooth edge transform is negligible.
        stop = np.searchsorted(omega,(150 if steps >= 64 else 100)/eps)
        one,three,w = one[:stop],three[:stop],w[:stop]
        cov,source,six,subtracted = ordinary_kernels(omega[:stop],space)
        variance = np.sum(w*cov*abs(one)**2)
        p = np.sum(w*source*(one.conj()*three).real)
        ordinary = np.sum(w*six*abs(three)**2)
        modified = np.sum(w*subtracted*abs(three)**2)
        reflected = np.sum(w*cov*(one**2).real)
        atom_norm,cross,cubic = reflected_atoms(t,f,space)
        joint.extend(joint_gram(level,t,f,space,omega[:stop],one,w,cov))
        if not reflected > atom_norm > 0:
            raise ArithmeticError("missing positive KL cut")
        for label,kappa,u,reflected_u in (
            ("Gaussian",0.,0.,0.), ("drop6",COUPLING,0.,0.),
            ("source",COUPLING,ordinary,cubic), ("local_shift",COUPLING,modified,cubic)):
            m4 = 3*variance**2+24*kappa*p
            m6 = 15*variance**3+360*kappa*variance*p+360*kappa**2*u
            q13 = 6*kappa*cross
            q33 = 6*reflected**3 + 36*kappa**2*reflected_u
            ratio = q13**2/(reflected*q33)
            rows.append(dict(model=label,level=level,epsilon=eps,variance=variance,
                             moment4=m4,moment6=m6,scaled6=m6*eps**3,
                             Q11=reflected,atom_norm=atom_norm,Q13=q13,Q22=2*reflected**2,
                             Q33=q33,ratio=ratio,unit_min=1-np.sqrt(ratio),
                             critical_kappa=reflected**2/(np.sqrt(6)*abs(cross)),
                             ordinary_minor=variance*m6-m4**2))
    return rows,joint


def log_spectrum():
    # Stieltjes inversion with u=log(lambda-2), subtract the step at log(s+2).
    rows = []
    for s in (0,1,10,1e2,1e4,1e8,1e16,1e32,1e64):
        x = np.log(2+s)
        def remainder(t):
            return (1/((x-t)**2+pi*pi)-1/((x+t)**2+pi*pi))/(1+np.exp(t))
        tail = np.arctan(pi/x)/pi+quad(remainder,0,64,epsabs=1e-15)[0]
        value = 1/(s+1)+tail
        rows.append(dict(p_squared=s,log_kernel=1/x,KL=value,relative_error=abs(value*x-1),
                         total=value+1/(s+2)+1/(s+3)))
    return rows

def joint_gram(level,t,f,space,omega,one,w,kernel):
    """Degrees 1,3 for three future translations of one test. Sum-of-times kernel."""
    rows = []
    elements = []
    for delay in (0,.25,.5,.75,1.):
        cov = np.sum(w*kernel*(one**2*np.exp(-1j*omega*delay)).real)
        _,p,u = reflected_atoms(t,f,space,delay)
        elements.append((cov,p,u))
    for name,kappa,complete in [("Gaussian",0,False),("drop6",COUPLING,False),
                                ("source",COUPLING,True),("local_shift",COUPLING,True)]:
        matrix = np.zeros((6,6))
        for i in range(3):
            for j in range(3):
                cov,p,u = elements[i+j]
                matrix[i,j] = cov
                matrix[i,j+3] = matrix[i+3,j] = 6*kappa*p
                matrix[i+3,j+3] = 6*cov**3 + complete*36*kappa**2*u
        scale = np.sqrt(np.diag(matrix))
        minimum = np.linalg.eigvalsh(matrix/np.outer(scale,scale))[0]
        row = dict(model=name,level=level,unit_min=minimum)
        row.update({f"g{i}{j}":matrix[i,j] for i in range(6) for j in range(i,6)})
        rows.append(row)
    return rows
