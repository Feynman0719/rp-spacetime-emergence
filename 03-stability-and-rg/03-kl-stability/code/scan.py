"""Three spins, six spectra, two sides of isotropy. Bounds use full mass moments."""
from model import *
run=Run('scan',72801)
raw=[];full=[];sl=[];audit=[];table=[]
for name in MSET:
    run.say('spectrum',name)
    l,w=measure(name,96);Z=sum(w/(1+l));E=np.sqrt(1+l)
    moments=[sum(w/E**j)/Z for j in (3,1,1)]
    for side in (1,-1):
        seq=[]
        for j in range(2,15):
            delta=2.**(-j);v=1+side*delta
            B=[]
            for z in (0.,.25,.5,.75,.9,1.):
                a=vals(name,v,z,N=12,m=96)
                raw.append([name,side,j,v,delta,z,*a])
                B.append(a)
            a=np.max(B,axis=0)
            d=dict(name=name,side=side,j=j,v=v,delta=delta,tau=abs(v*v-1)/2,Z=Z,**dict(zip(KEYS,a)))
            for tag in ['S','D','F']:
                d['h'+tag+'_ratio']=d['h'+tag]/delta
                d['d'+tag+'_ratio']=d['d'+tag]/delta**2
            seq.append(d);full.append(d)
            if j in (2,4,7,12):
                b=peak(name,v,(0.,.25,.5,.75,.9,1.),N=12,m=168)
                c=peak(name,v,(0.,.25,.5,.75,.9,1.),N=20,m=168)
                t=peak(name,v,np.linspace(0.,1.,17),N=12,m=96)
                audit.append([name,side,j,max(abs(b-a)),max(abs(c-b)),min(c-b),max(abs(t-a)),*c])
        for i,tag in enumerate(['S','D','F']):
            f=lambda D,part:np.polyfit(np.log([v['delta'] for v in D]),np.log([v[part+tag] for v in D]),1)[0]
            vis=[r for r in seq if r['d'+tag]>1e-12]
            sl.append([name,side,tag,f(seq[-6:],'h'),len(vis),f(vis,'d') if len(vis)>=3 else 'NA',
                        f(seq[-6:],'d') if name=='atom' else 'NA',seq[-1]['h'+tag+'_ratio']])
            R=[r['h'+tag]/r['tau'] for r in seq]
            table.append([name,side,tag,Z,moments[i],min(R),max(R),[16,18,464][i]*moments[i]])
run.save('slices','name side j v delta z '+' '.join(KEYS),raw)
rows(run,'defects',full)
run.save('slopes','name side spin h_slope d_visible d_window_slope d_tail_atom h_over_last_gap',sl)
run.save('audit','name side j mass_error N_change min_growth z_change '+' '.join(KEYS),audit)
run.save('constants','name side spin Z moment h_tau_min h_tau_max rigorous_upper',table)
run.check('linear',run.metric('max_linear_error',max(abs(t[3]-1) for t in sl))<.01)
run.check('quadratic_pole',max(abs(t[6]-2) for t in sl if t[0]=='atom')<.01)
run.check('quadrature',run.metric('max_quad',max(t[3] for t in audit))<2.e-8)
run.check('nested',min(t[5] for t in audit)>-5.e-11)
run.metric('max_N_change',max(t[4] for t in audit));run.metric('max_angle_change',max(t[6] for t in audit))
run.check('uniform_upper',all(t[5]>0 and t[6]<t[7] for t in table))
run.check('two_charges',max(max(abs(t['hM']-t['hD']),abs(t['dM']-t['dD'])) for t in full)<2.e-12)
run.done()
