import numpy as np
rng=np.random.default_rng(2026)
# ---------------- Part A: cohort dose-response ----------------
NC=7;med=np.array([60,22,30,40,60,80,110.]);sig=0.45;w=2.0
def cohort(n,patient,pi_other=0.35):
    R=med*np.exp(sig*rng.standard_normal((n,NC)))
    if patient:
        sym=rng.random(n)>pi_other           # True: symptom node is circuit 1 (drug target circuit)
        R[sym,0]=np.abs(rng.normal(10,4,sym.sum()))   # decompensated at the margin
        R[~sym,0]=R[~sym,0]                  # symptom node elsewhere: circuit 1 keeps normal reserve
        R[:,1:]*=0.9                         # comorbid load: slightly lower reserve elsewhere
        return R,sym
    return R,np.ones(n,bool)
doses=np.linspace(0,150,151)
def Y(R,x): return 1/(1+np.exp(-(x-R)/w))
n=4000
Rp,symp=cohort(n,True);Rh,_=cohort(n,False)
A={}
A['x']=doses
A['ther_pat_all']=symp.mean()*np.array([Y(Rp[symp,0],x).mean() for x in doses])
A['ther_pat_sym']=np.array([Y(Rp[symp,0],x).mean() for x in doses])
A['ther_healthy']=np.array([Y(Rh[:,0],x).mean() for x in doses])
A['se_pat']=np.array([[ (Rp[:,j]<x).mean() for x in doses] for j in range(1,NC)])
A['resp_ceiling']=A['ther_pat_all'].max()
def ec50(curve): return doses[np.argmax(curve>=0.5*curve.max())]
A['ec50_pat_sym']=ec50(A['ther_pat_sym']);A['ec50_healthy']=ec50(A['ther_healthy'])
# ---------------- Part B: pre-symptomatic probe ----------------
def probe_auc(rho,noise,n=20000,te=50,horizon=10,seed=7):
    r=np.random.default_rng(seed)
    r_=np.exp(0.35*r.standard_normal(n));K=65*np.exp(0.25*r.standard_normal(n))
    Tonset=K/r_;asym=Tonset>te
    Rchain=K-r_*te                      # remaining chain reserve at exam time
    Rp0=60*np.exp(0.4*r.standard_normal(n))
    Rprobe=rho*(Rchain*1.5)+(1-rho)*Rp0+noise*r.standard_normal(n)*20
    y=(Tonset<=te+horizon)[asym];s=-(Rprobe[asym])   # lower reserve -> higher score
    # AUC via ranks
    o=np.argsort(s);ranks=np.empty(len(s));ranks[o]=np.arange(1,len(s)+1)
    n1=y.sum();n0=len(y)-n1
    auc=(ranks[y].sum()-n1*(n1+1)/2)/(n1*n0)
    return auc,y,s,y.mean(),asym.mean()
rhos=[0,0.25,0.5,0.75,1.0];noises=[0,0.5,1,2]
B={'rhos':rhos,'noises':noises}
B['auc']=np.array([[probe_auc(rh,nz)[0] for rh in rhos] for nz in noises])
_,yb,sb,prev,pasym=probe_auc(0.75,0.5);B['prev']=prev;B['pasym']=pasym
def roc(y,s):
    o=np.argsort(-s);yy=y[o];tp=np.cumsum(yy)/yy.sum();fp=np.cumsum(~yy)/(~yy).sum();return fp,tp
B['roc']={}
for rh in (0,0.5,1.0):
    _,y,s,_,_=probe_auc(rh,0.5);B['roc'][rh]=roc(y,s)
# ---------------- Part C: time courses ----------------
t=np.linspace(0,42,2000)
def clipn(v,lo,hi): return np.clip((v-lo)/(hi-lo),0,1)
d0=40.
def ssri(f0,tau=21.): 
    g=1-f0*np.exp(-t/tau);return np.clip((d0*g-5)/(d0-5),0,1)
C={'t':t}
C['ssri']=ssri(0.9);C['ssri_pind']=ssri(0.6)
gse=1-0.6*(1-np.exp(-t/5.));C['se_transient']=np.clip((d0*gse-15)/(d0-15),0,1)
gse2=1-0.2*(1-np.exp(-t/5.));C['se_persist']=np.clip((d0*gse2-25)/(d0-25),0,1)
def ket(doses_days,tauP=4.,a=1.0):
    dt=t[1]-t[0];P=np.zeros_like(t);u=np.zeros_like(t)
    for d in doses_days: u+=np.where(t>=d,np.exp(-(t-d)/0.25),0)
    for i in range(1,len(t)): P[i]=P[i-1]+dt*(a*u[i-1]*6-P[i-1]/tauP)
    return u,P
u1,P1=ket([0]);Pn=P1.max()
u2,P2=ket([0,2,4,7,9,11])
h=0.3*Pn;C['ket_single']=P1/(P1+h);C['ket_repeated']=P2/(P2+h)
C['ket_dissoc']=np.clip((d0*u1-12)/(d0-12),0,1)
C['ket_single_half_time']=t[np.argmax(C['ket_single']>0.5*C['ket_single'].max())]
# summary numbers
def t50(c): return t[np.argmax(c>=0.5)]
C['t50_ssri']=t50(C['ssri']);C['t50_ssri_pind']=t50(C['ssri_pind'])
C['ket_below']=t[np.argmax((C['ket_single']<0.2)&(t>1))];C['ket_peak']=C['ket_single'].max()
if __name__=='__main__':
    print('ceiling',A['resp_ceiling'],'EC50 pat(sym)',A['ec50_pat_sym'],'healthy',A['ec50_healthy'])
    print('AUC table (rows noise',noises,'cols rho',rhos);print(np.round(B['auc'],2))
    print('prev onset within 10y among asymptomatic',B['prev'],'asym frac',B['pasym'])
    print('t50 ssri',C['t50_ssri'],'pind',C['t50_ssri_pind'],'ket falls <0.2 at day',C['ket_below'])
    print('se transient peak',C['se_transient'].max(),'at end',C['se_transient'][-1],'persist end',C['se_persist'][-1])
    print('ket single max',C['ket_single'].max(),'rep max',C['ket_repeated'].max(),'rep at day 21',C['ket_repeated'][np.argmin(abs(t-21))])
