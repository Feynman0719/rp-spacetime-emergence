#!/usr/bin/env python3
"""Part VII. Recompute finite checks and conditional model verdicts. No continuum inference."""
import csv
from fractions import Fraction as F
from itertools import product
from math import cosh, sinh, log, sqrt
from pathlib import Path
import sys
import io
import subprocess
import numpy as np
from numpy.linalg import norm, eigvalsh, matrix_rank
import scipy
from scipy.linalg import expm
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parent
WRITE=sys.argv[1:]==["--write"]
if sys.argv[1:] and not WRITE:
    raise SystemExit("Use --write to regenerate the tables, or no arguments to check.")
def require(ok, context):
    if not ok:
        raise ValueError(context)
def close(a,b,tol=2e-11):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
def fmt(x):
    if isinstance(x,(float,np.floating)):
        return "0" if abs(x)<1e-12 else format(x,".11g")
    return str(x)
def table(name,header,rows):
    out=io.StringIO()
    w=csv.writer(out,lineterminator="\n")
    w.writerow(header.split())
    for row in rows:
        require(len(row)==len(header.split()),name)
        w.writerow([fmt(x) for x in row])
    f=ROOT/"data"/(name+".csv")
    if WRITE: f.write_text(out.getvalue())
    require(f.read_text()==out.getvalue(),name+" table mismatch")
    print(f"PASS  {name:24} {len(rows):4d} rows")
def hermitian_fn(a,f):
    d,u=np.linalg.eigh(a)
    return np.einsum("ik,jk,k->ij",u,u.conj(),f(d))
def entropy(a,b):
    return np.trace(a@(hermitian_fn(a,np.log)-hermitian_fn(b,np.log))).real
def modular(r):
    d,u=np.linalg.eigh(r)
    h=hermitian_fn(r,lambda x:x**.25)
    n=len(r)
    matrix=np.kron(h.T,h)
    price=sum(norm(h@np.outer(a,b.conj())@h) for a in u.T for b in u.T)
    close(price,np.trace(matrix).real)
    close(price,sum(d**.25)**2)
    close(np.einsum("ij,j->i",matrix,np.eye(n).flatten(order="F")),hermitian_fn(r,np.sqrt).flatten(order="F"))
    return price
def qubits():
    r=np.array([[.25,.125],[.125,.75]])
    I=np.eye(2)
    nu=modular(r)
    rows=[]
    for i in range(33):
        z=F(i,64)
        t=float(z)
        delta=((1+z)**2-1)/4
        require(F(1,4)*(F(3,4)-delta)-F(1,64)>=F(3,32),"T determinant")
        require((1+z)**2/4+F(3,4)-delta==1,"trace")
        a=np.diag([t,0])
        T=r-np.diag([0,float(delta)])
        s=(I+a)@T@(I+a)
        y=np.linalg.solve(I+a,hermitian_fn(s,np.sqrt))
        close(y@y.T,T)
        require(min(eigvalsh(r-T))>=0,"column domination")
        close((r-T)@a,0)
        val=np.trace(s@(I-np.linalg.inv(I+a))-r@a)
        j=z*z/4
        close(val,float(j))
        close(norm(hermitian_fn(s,np.sqrt)-y)**2,val)
        v=eigvalsh(s-r)[-1]
        close(v,sqrt(float(delta)**2+(t/8)**2))
        comm=norm(r@s-s@r)
        require((comm>0)==(i!=0),"commutator")
        D=entropy(s,r)
        require(v*v/4-1e-13<=val<=min(v,D,(1-sqrt(min(eigvalsh(r))))**2)+1e-13,"cost bounds")
        rows.append([z,j,val,v,D,entropy(r,s),nu,modular(s),comm])
    require(rows[-1][1]==F(1,16),"half cost")
    close(rows[-1][3],sqrt(26)/16)
    table("qubits","t J_exact J_dual TV D_tau_rho D_rho_tau nu_rho nu_tau comm_HS",rows)
    print("      t=1/2   J=1/16   TV=sqrt(26)/16   D=%.10f   nu=%.10f"%(rows[-1][4],nu))
    rows=[]
    for n in (2,3,5,8):
        for k in range(1,9):
            idx=np.arange(n)[:,None]
            u=np.exp(2j*np.pi*idx@idx.T/n)/sqrt(n)
            r=np.diag((np.arange(n)+1)**(k/4))
            r=r/np.trace(r)
            s=u@r@u.conj().T
            ch=hermitian_fn(s,np.sqrt)
            root=np.trace(ch@hermitian_fn(r,np.sqrt)).real
            D=entropy(s,r)
            measured=sum(np.maximum(np.sqrt(s.diagonal().real)-np.sqrt(r.diagonal()),0)**2)
            require(measured<=2-2*root+1e-11 and 2-2*root<=D+1e-11,"entropy comparison")
            rows.append([n,k,measured,2-2*root,D,modular(s)])
    table("entropy","n power_index basis_lower Hellinger_upper D nu",rows)
    rows=[]
    for k in (2,3,4,6,8,10,15,20):
        a,b=np.exp(-k*k),1/k
        j=(np.sqrt(a)-np.sqrt(b))**2
        D=b*(np.log(b)+k*k)+(1-b)*np.log((1-b)/(1-a))
        require(j<=1/k and D>0,"entropy reverse")
        rows.append([k,j,D])
    table("reverse","k J D_tau_rho",rows)

def residual():
    # Exact standard-form modular action in finite dimension. Translation is trivial here.
    r=np.diag([.8,.2])
    omega=hermitian_fn(r,np.sqrt).flatten()
    G=-np.diag(np.log(np.array([a/b for a in (.8,.2) for b in (.8,.2)])))/(2*np.pi)
    C=.37*np.diag([0.,1.,-1.,0.])
    flip=np.eye(4)[[0,2,1,3]]
    rows=[]
    for t in (-2,-.3,0,.4,2):
        d=expm(1j*t*G)
        b=expm(1j*t*(G-C))
        v=d@b.conj().T
        close(v,expm(1j*t*C))
        close(flip@v.conj()@flip,v)
        close(v@omega,omega)
        close(d.conj().T@b,v.conj().T)
        close(v@expm(.7j*C),expm(1j*(t+.7)*C))
        rows.append([t,norm(v-np.eye(4),2),norm(v@omega-omega),norm(d-v@b)])
    table("residual","r norm_V_minus_one vacuum_error product_error",rows)
    rows=[]
    eta=np.diag([1.,-1.,-1.,-1.])
    def B(t):
        b=np.eye(4)
        b[:2,:2]=[[cosh(t),sinh(t)],[sinh(t),cosh(t)]]
        return b
    def q(p):
        x=np.array([p[1],p[0],0.,0.])
        return x/sqrt(-x@eta@x)
    k=np.diag([1.,1.,-1.,-1.])
    v=np.array([sqrt(2.),0.,1.,0.])
    def area(p):
        return np.sin(p[2]*v[3]-p[3]*v[2])
    for a in (0.,.5,1.5):
        p=np.array([sqrt(1+a*a+.25),.5,0.,a])
        close(p@eta@q(p),0)
        close(q(p)@eta@q(p),-1)
        close(area(k@p),-area(p))
        for t in (.03,.5,1.1):
            close(q(B(t)@p),B(t)@q(p))
            close(area(B(t)@p),area(p))
            # Test the telescoping relation for a continuous bounded phase.
            f=lambda x: .2*np.sin(x[1])
            ps=[B(-t*j)@p for j in range(10)]
            av=np.mean([f(x)-f(y)-2*t*area(x) for x,y in zip(ps,ps[1:])])
            close(av+2*t*area(p),(f(p)-f(ps[-1]))/9)
            # The scalar and the unit vector q span the active plane.
            C=.03j*np.array([[0,-1],[1,0]])
            D=expm(1j*t*C)
            close(D.conj().T@D,np.eye(2))
            close(D.conj(),D)
            close(expm(np.pi*C/2).conj(),expm(-np.pi*C/2))
            require(norm(D-np.eye(2),2)<=.03*t+1e-13,"bounded residual")
            rows.append([a,t,area(p),av,norm(D-np.eye(2),2)])
    table("shell","p3 rapidity oriented_phase finite_orbit_mean spin_plane_error",rows)
    rows=[]
    for t in (.04,.7,1.1):
        b=np.diag([np.exp(t/2),np.exp(-t/2)])
        for z in (1.,1j,2-1j):
            n=np.array([[1,z],[0,1]],complex)
            c=b@n@np.linalg.inv(b)@np.linalg.inv(n)
            close(c[0,1],np.expm1(t)*z)
            rows.append([t,z.real,z.imag,abs(c[0,1])])
    table("shears","r Re_z Im_z commutator_entry_abs",rows)
    rows=[]
    for n in (1,2,4,8,16,32,64,128,256):
        v=np.r_[(-1.)**np.arange(n)/sqrt(n),0.]
        w=np.roll(v,1)
        close(norm(v+w),sqrt(2/n))
        close(norm(v-w),sqrt(4-2/n))
        rows.append([n,norm(v+w),norm(v-w)])
    table("shift","band_count plus_error norm_lower",rows)
    rows=[]
    for width,freq in product((.08,.25,.6),(-3.,-.5,2.,4.)):
        integ=quad(lambda x:x*np.sin(width*x*freq)*np.exp(-x*x/2)/(width*sqrt(2*np.pi)),
                   -12,12,epsabs=1e-12)[0]
        exact=freq*np.exp(-.5*(width*freq)**2)
        close(integ,exact)
        rows.append([width,freq,integ,exact])
    table("moments","delta spectral_point integral formula",rows)

def h(x):
    return 0. if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
def markov():
    rows=[]
    for p,q in product(np.linspace(0,1,11),repeat=2):
        for rate in (.25,1.):
            j=np.zeros((2,2,3))
            for x,r in enumerate((p,q)):
                for y,s in enumerate((1-r,r)):
                    j[x,y,y]=.5*s*(1-rate)
                    j[x,y,2]=.5*s*rate
            cmi=0
            for x,y,z in product(range(2),range(2),range(3)):
                if j[x,y,z]>0:
                    cmi+=j[x,y,z]*log(j[x,y,z]*j[:,:,z].sum()/(j[x,:,z].sum()*j[:,y,z].sum()))
            gap=h(.5*(p+q))-.5*(h(p)+h(q))
            close(cmi,rate*gap)
            require(rate*(p-q)**2/2-1e-13<=cmi<=rate*log(2)*abs(p-q)+1e-13,"Markov bounds")
            rows.append([p,q,rate,gap,cmi])
    table("recovery","p q erasure mutual_information conditional_information",rows)

def models():
    # The analytic input is explicit. Finite ranks below encode the projected range types.
    E=np.eye(3)
    vac=np.diag([1.,0.,0.])
    v=np.eye(3)[:,0]
    cases=[("massive_scalar","A9.2","full"),("massless_scalar","A9.2","full"),
           ("massive_deformation","A4.8","vac"),("continuous_spin","A4.13","vac"),
           ("scalar_x_hidden","VII5.1","visible")]
    rows=[]
    for name,source,key in cases:
        if key=="visible":
            P=np.kron(E,vac)
            W=np.kron(E,v[:,None])
        else:
            P=E if key=="full" else vac
            W=E if key=="full" else v[:,None]
        close(W.T@W,np.eye(W.shape[1]))
        close(W@W.T,P)
        d=len(P)
        close(P@P,P)
        x=np.arange(1,d+1)
        miss=np.trace(np.diag(x/x.sum())@(np.eye(d)-P))
        rank=matrix_rank(P)
        collapsed=rank==1
        cyclic=rank==d
        require(cyclic==(abs(miss)<1e-12),"joint support")
        lower=miss**2/2
        nu="1" if collapsed else ("visible" if key=="visible" else "finite_gt_1")
        rows.append([name,source,key,rank,d,miss,lower,collapsed,cyclic,nu,cyclic])
    require([r[-1] for r in rows]==[True,True,False,False,False],"model test")
    table("models","model input range proxy_rank proxy_dim proxy_missing proxy_CMI_lower_eta1 vacuum_exact asymptotic_loss_zero nuclear_index dense_X",rows)
    rows=[]
    for n in (1,2,3):
        axes=np.eye(3)[:n]
        rank=matrix_rank(axes)
        common=3-rank
        corner=sqrt(3) if rank==3 else "unbounded"
        rows.append([n,rank,common,corner,rank==3,rank>=2])
    table("axes","pairs rank common_edge_dim cube_radius_over_R LMR_collapse_A4.13 deformation_collapse_A4.8",rows)
    rows=[]
    for m,k in product((0.,1.),(.1,.5,1.)):
        p=np.array([.3,.6,.2])
        q=np.array([.45,-.1,.7])
        ep,eq=[sqrt(m*m+x@x) for x in (p,q)]
        close(ep*ep-p@p,m*m)
        phases=np.exp(1j*k*(ep*q-eq*p))
        # Free rows use phase one, irrespective of the massive deformation parameter.
        close(abs(phases),np.ones(3))
        if m: require(abs(phases[0]-phases[1])>1e-4,"distinct deformation phases")
        char=quad(lambda u:np.cos(k*np.cos(u)),0,2*np.pi)[0]/(2*np.pi)
        close(char,np.cos(k*np.cos(2*np.pi*np.arange(128)/128)).mean())
        rows.append([m,k,ep,eq,abs(phases[0]-phases[1]) if m else 0,char])
    table("kinematics","mass sample_scale Ep Eq massive_phase_difference circle_character",rows)

def access():
    rows=[]
    for t in (-.2,.5,1.):
        A=np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,t]])
        B=A.copy()
        B[2,2]=0
        def shift(x,r):
            u=np.diag(np.exp(1j*r*np.arange(len(x))))
            return u@x@u.conj().T
        def word(x,ts):
            z=np.eye(len(x),dtype=complex)
            for r in ts: z=z@shift(x,r)
            return z
        cols=[np.linalg.matrix_power(A,j)[:,0] for j in range(3)]
        require(matrix_rank(cols[:2])==2 and matrix_rank(cols)==3,"depth")
        embed=np.eye(5)[:,[0,2,4]]
        # The enlarged representation uses the same energies on the embedded coordinates.
        extended=embed@A@embed.T
        for n in range(1,6):
            err=0.
            for ts in product((0.,1/3,-.75),repeat=n):
                z=word(A,ts)
                err=max(err,abs(z[0,0]-word(B,ts)[0,0]))
                close(word(extended,[r/2 for r in ts]),embed@z@embed.T)
            if n<5: close(err,0.)
            else: close(err,abs(t))
            rows.append([t,n,3**n,err,3,5])
    table("access","diagonal length sample_count max_difference original_dim enlarged_dim",rows)

if __name__=="__main__":
    print("Part VII | reproducible finite tests")
    print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__)
    result=subprocess.check_output([sys.executable,"-B","audit/ladder.py"],cwd=ROOT,text=True)
    print(result,end="")
    residual()
    qubits()
    markov()
    models()
    access()
    print("PASS  finite diagnostics and conditional verdicts")
    print("No inference of continuum localization, nuclearity or strong convergence from samples.")
