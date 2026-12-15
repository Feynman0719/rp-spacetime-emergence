"""Unit tangent 45-degree reflected kernels, both fermion charges."""
from model import *
run=Run('kernel',71602)
slices=[];maxima=[];cut=[];aud=[];fits=[];tr=[]
def result(p,j,A):
    return dict(eps=p['eps'],r0=p['r0'],s=p['s'],t=p['t'],gap=p['gap'],r=p['r'],y=p['y'],
        scheme=SC[j],**dict(zip(KEYS,A)),deltaF=max(A[:2]),**{'delta'+str(xi):max(A[i:i+4]) for xi,i in [(0,2),(1,6),(3,10)]})
for e in [0.,.1]:
    for r0 in [1.4,.75,1.]:
        flow=Flow(e,r0)
        run.say('eps r0',e,r0)
        for t in (5,10,20,40,50,100,500):
            if t>flow.point(3.2)['t']:continue
            p=flow.at(t)
            for j,A in enumerate(peak(p['r'],p['y'])):cut.append(result(p,j,A))
        for h,s in enumerate(np.linspace(0,3.2,65)):
            p=flow.point(s);r=p['r'];y=p['y']
            D=[]
            for z in (0.,.5,.85,1.):
                A=kernels(z,r,y)
                for j,a in enumerate(A):slices.append(dict(z=z,**result(p,j,a)))
                D.append(A)
            vals=np.max(D,axis=0)
            for j,v in enumerate(vals):maxima.append(result(p,j,v))
            if h in (0,8,20,40,64):
                B=peak(r,y,m=196,nx=44)
                P=peak(r,y,N=15,m=224,nx=44)
                many=peak(r,y,grid=np.linspace(0,1,13))
                for j in range(3):
                    aud.append([e,r0,s,SC[j],max(abs(vals[j]-B[j])),max(abs(P[j]-B[j])),min(P[j]-B[j]),max(abs(many[j]-vals[j])),*P[j]])
        if r0!=1:
            for key in SC:
                for item in ['hF','h0p','h1p','h3p','deltaF']+(['dF','d1p'] if key=='kin' else []):
                    D=[p for p in maxima if p['eps']==e and p['r0']==r0 and p['scheme']==key and 1.e-5<abs(p['gap'])<.004]
                    slope=np.polyfit(np.log(abs(np.array([p['gap'] for p in D]))),np.log([p[item] for p in D]),1)[0]
                    fits.append([e,r0,key,item,len(D),slope])
for r in [.75,.98,1.,1.02,1.4]:
    for z in [0.,.1,.5,.88,1.,-.7,-1.]:
        b=kernels(z,r,.02,N=14,m=192)[0]
        a=np.r_[poleF(1/np.sqrt(r),z),kineticpsi(np.sqrt(r),z)]
        tr.append([r,z,*a,*b[:4],max(abs(b[:4]-a))])
rows(run,'slices',slices);rows(run,'defects',maxima);rows(run,'cutoff',cut)
run.save('audit','eps r0 s scheme quad order_diff min_growth angle_diff '+' '.join(KEYS),aud)
run.save('slopes','eps r0 scheme observable count gap_slope',fits)
run.save('poles','r z dF hF df hf dFL hFL dfL hfL error',tr)
run.check('residue_vs_laguerre',run.metric('pole_error',max(x[-1] for x in tr))<2.e-11)
run.check('quadrature',run.metric('quad_error',max(x[4] for x in aud))<2.e-10)
run.check('nested',min(x[6] for x in aud)>-1.e-10)
run.metric('max_Nchange',max(x[5] for x in aud))
run.metric('max_change_13z',max(x[7] for x in aud))
run.check('charge_conjugates',max(abs(t['h%dp'%i]-t['h%dm'%i]) for i in (0,1,3) for t in slices)<1.e-12)
run.check('isotropic_power',max(max(t[k] for k in KEYS) for t in maxima if t['r0']==1 and t['scheme']!='strict')<2.e-11)
run.check('kinetic_scaling',max(abs(x[-1]-(2. if x[3] in ('dF','d1p') else 1)) for x in fits if x[2]=='kin')<.004)
run.check('linear_h',max(abs(x[-1]-1) for x in fits if x[3].startswith('h'))<.025)
run.done()
