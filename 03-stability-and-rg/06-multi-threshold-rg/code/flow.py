"""Reintegrate both models, compare the archived RG flow, and follow skew operators."""
from residual import *
from scipy.integrate import solve_ivp
run=Run('flow',90101)
def solve(m,e,r0,grid):
    # ln(1+t), completely independent laboratory variables
    def law(x,U):
        b,f,H=U;g=np.exp(H)
        if m=='Y':
            a=(3*b*f*f+2*b*b*f+b**3+4*f**3)/(b*f**3*(f+b)**2)
            rhs=[g*(f*f-b*b)/(b*f**3),4*g*(b-f)/(3*b*(b+f)**2),e-2*g*a]
        else: # b=c_A, f=v_psi
            rhs=[2*g*(f*f-b*b)/(3*f*b),4*g*(b-f)*(4*f*f+3*f*b+b*b)/(3*b*(b+f)**2),e-4*g/(3*f)]
        return np.exp(x)*np.array(rhs)
    X=np.log1p([p['t'] for p in grid])
    ini=([r0,1] if m=='Y' else [1,r0])+[np.log(.02)]
    result=solve_ivp(law,[0,X[-1]],ini,t_eval=X,method='DOP853',rtol=4e-13,atol=5e-16)
    assert result.success
    b,f,H=result.y
    return (b/f,np.exp(H)/f**3) if m=='Y' else (f/b,np.exp(H)/b)
trajectory=[];original=[];tails=[];fits=[];counts=[];cuts=[]
def table(tag,rows):run.save(tag,' '.join(rows[0]),[list(a.values()) for a in rows])
def metrics(d):
    # diag(1,w^2,w^2,w^2). Both fields in the same geometric-mean units.
    return abs(d)/2,abs(d)/(2*(1+d))
for model,module,epss,stop in [('Y',Y,(0.,.1,1.),4.4),('Q',Q,(0.,.1),3.2)]:
    path=Path(__file__).resolve().parent.parent/'inputs'/('yukawa.csv' if model=='Y' else 'qed.csv')
    run.say(model,'archived input',sha(path))
    with path.open() as f:previous=list(csv.DictReader(f))
    for eps in epss:
        for initial in [1.4,.75,1.]:
            run.say('model eps r0',model,eps,initial)
            old=[a for a in previous if float(a['eps'])==eps and float(a['r0'])==initial]
            end=stop if model=='Y' else 10.
            obj=module.Flow(eps,initial,stop=end)
            points=[obj.point(float(a['s'])) for a in old];rr,yy=solve(model,eps,initial,points)
            for a,b,r,y in zip(old,points,rr,yy):
                original.append([model,eps,initial,b['s'],abs(float(a['r'])-b['r']),abs(float(a['y'])-b['y']),
                    abs(float(a['t'])-b['t'])/(1+b['t']),abs(b['r']-r),abs(b['y']-y)])
            for j,p in enumerate(points):
                if j%2 or (initial==1 and j%32):continue
                d=p['gap'];y=p['y'];tp,tm=metrics(d)
                for k,(ref,obs,R,S,charge) in sample(model,d,y).items():
                    epsres=y*abs(d)*R
                    tau=tp if k in ('Yphi','Qpsi0','Qpsi1','Qpsi3') else tm
                    trajectory.append(dict(channel=k,eta=eps,r0=initial,s=p['s'],t=p['t'],gap=d,y=y,
                        tau=tau,tau_max=max(tp,tm),width=tp+tm,h_ref=ref,h_obs=obs,epsilon=epsres,
                        eps_over_tau=epsres/tau if tau else 0,eps_over_y_gap=R,strict_ratio=S,
                        abs_h_difference=abs(obs-ref),charge_diff=charge))
            if initial==1.:continue
            for t in (1,5,10,20,40,100,200,500):
                if t>=points[-1]['t']:continue
                p=obj.at(t);d=p['gap'];y=p['y'];tp,tm=metrics(d)
                for k,R in sample(model,d,y,only=True).items():
                    cuts.append([k,eps,initial,t,d,y,max(tp,tm),y*abs(d)*R])
            # Both sides, deeply in the IR. Work with gap from its log ODE, never r-1.
            grid=np.linspace(3.,4.4,29) if model=='Y' else np.linspace(7.,10.,31)
            local=[]
            for s in grid:
                p=obj.point(s);d=p['gap'];y=p['y'];tp,tm=metrics(d)
                for k,R in sample(model,d,y,only=True).items():
                    tau=tp if k in ('Yphi','Qpsi0','Qpsi1','Qpsi3') else tm
                    row=dict(channel=k,eta=eps,r0=initial,s=s,t=p['t'],gap=d,y=y,tau=tau,width=tp+tm,
                        epsilon=y*abs(d)*R,eps_over_tau=y*abs(d)*R/tau,eps_over_y_gap=R)
                    local.append(row);tails.append(row)
            for k in labels[model]:
                seq=[row for row in local if row['channel']==k]
                visible=[row for row in trajectory if row['channel']==k and row['eta']==eps and row['r0']==initial]
                dif=np.diff([row['epsilon'] for row in visible])
                counts.append([k,eps,initial,len(dif),int(sum(dif>0)),max(dif),visible[0]['epsilon'],
                    max(v['epsilon'] for v in visible),visible[-1]['epsilon'],seq[-1]['eps_over_tau']])
                t=np.array([p['t'] for p in seq])
                g=(7/15 if model=='Y' else 3.)*(eps or 1.)
                for key,exp in [('tau',g),('width',g),('epsilon',g+(0 if eps else 1)),('eps_over_tau',0 if eps else 1.)]:
                    slope=-np.polyfit(t if eps else np.log(t),np.log([row[key] for row in seq]),1)[0]
                    fits.append([k,eps,initial,key,len(seq),exp,slope,abs(slope-exp)])
run.save('crosscheck','model eta r0 s stored_r stored_y stored_t_rel lab_r lab_y',original)
table('trajectory',trajectory);table('tail',tails)
run.save('fit','channel eta r0 quantity n predicted measured absolute_error',fits)
run.save('monotonicity','channel eta r0 steps increases max_jump initial_epsilon peak_epsilon final_epsilon late_ratio',counts)
run.save('cutoff','channel eta r0 t gap y tau_max epsilon',cuts)
run.check('original_rg',run.metric('archive_error',max(max(a[4:7]) for a in original))<1e-10)
run.check('independent_rg',run.metric('laboratory_error',max(max(a[7:]) for a in original))<1e-10)
run.check('equal_speed',max(max(u['h_ref'],u['h_obs'],u['epsilon']) for u in trajectory if u['r0']==1)<1.e-11)
run.check('triangle',max(u['abs_h_difference']-u['epsilon'] for u in trajectory)<1e-11)
run.check('charges',run.metric('charges',max(u['charge_diff'] for u in trajectory))<1e-11)
run.check('tail',run.metric('slope_error',max(a[-1] for a in fits))<.002)
run.check('decreases_late',all(b['epsilon']<a['epsilon'] for k,e,r in set((v['channel'],v['eta'],v['r0']) for v in tails) for line in [[v for v in tails if (v['channel'],v['eta'],v['r0'])==(k,e,r)]] for a,b in zip(line,line[1:])) and all(a[8]<a[6] for a in counts))
run.check('nonzero_sensitivities',min(a['eps_over_y_gap'] for a in tails)>.01)
run.done()
