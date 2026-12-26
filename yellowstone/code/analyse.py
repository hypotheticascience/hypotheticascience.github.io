import sys,numpy as np,json
from numpy.random import default_rng
def load(x,DAYS):
    R=[];rng=default_rng(640)
    for i in range(4):
        z=np.load(f'/tmp/work/ash/{x}{i}.npz');air=z['air'].cumsum(2)*float(z['m']);dep=z['dep'];m=float(z['m']);own=int(z['own']);h0=int(z['h0']);off=h0-h0//6*6
        by=[dep[dep[:,0]==j] for j in range(20)];
        for d in range(13,own,24):
            a=d+off; e=np.arange(60)
            dark=np.stack([air[:,a+k,k] for k in e],1)          # load overhead at elapsed k
            g=np.zeros((20,61));tot=np.zeros(20);wk=np.zeros(20)
            for j in range(20):
                q=by[j];q=q[(q[:,1]>=a)&(q[:,1]<a+DAYS*24)];el=q[:,2]-a
                g[j]=np.cumsum(np.bincount(np.minimum(el,60)+0,minlength=61))*m
                g[j,60]=0 if False else g[j,59]; tot[j]=len(q)*m;wk[j]=(el<168).sum()*m
            R.append((h0+int(d),dark,g,wk,tot))
    return R
def car(g,dark,dep,thr=1.0):
    x=0.;t=float(dep);c=None;dk=None;first=None
    while x<530 and t<59:
        fr=x/530*11;j=min(int(fr),10);w=fr-j;k=int(t)
        G=g[j,k]*(1-w)+g[j+1,k]*w;D=dark[j,k]*(1-w)+dark[j+1,k]*w
        if G>=.1 and first is None:first=(t,x)
        if G>=thr and c is None:c=(t,x)
        if D>=.1 and dk is None:dk=(t,x)
        x+= (30 if G>=thr else 55 if G>=.1 else 100)*.1;t+=.1
    return c,dk,first,(t if x>=530 else None),x
if __name__=="__main__":
  for x,D in(('d',3),('e',7),('m',30)):
    R=load(x,D);n=len(R);print('==',D,'day eruption, runs',n)
    names=['Denver']+[f'r{i}' for i in range(1,11)]+['Hays','Billings','Casper','SaltLake','Minneapolis','DesMoines','NewYork','Portland','KansasCity']
    for j in(0,11,12,13,14,15,16,17,18,19):
        t=np.array([r[4][j] for r in R]);w=np.array([r[3][j] for r in R]);print(f"{names[j]:12s} final mm p10/50/90 {np.percentile(t,[10,50,90]).round(1)} week1 {np.percentile(w,[10,50,90]).round(1)}")
    def first(j,key,thr):
        o=[]
        for r in R:
            a=r[key][j][:60];i=np.where(a>=thr)[0];o.append(i[0] if len(i) else 99)
        return np.percentile(o,[10,25,50,75,90])
    for j in(0,11):print(names[j],'dark hr',first(j,1,.1),'1mm hr',first(j,2,1.))
    for lim in(4,6,8,10): print('dark by hour',lim,'Denver %.0f%% Hays %.0f%%'%tuple(100*np.mean([ (r[1][j][:lim+1]>=.1).any() for r in R]) for j in(0,11)))
    for q in(10,100,300): print('final >=',q,'mm Denver %.0f%% Hays %.0f%%'%tuple(100*np.mean([r[4][j]>=q for r in R]) for j in(0,11)))
    for dep in(2,4,6,8,10,12):
        c=[car(r[2],r[1],dep) for r in R]
        print('leave',dep,'caught 1mm %.1f%%'%(100*np.mean([q[0] is not None for q in c])),'any ash .1mm %.1f%%'%(100*np.mean([q[2] is not None for q in c])),'cloud overhead %.1f%%'%(100*np.mean([q[1] is not None for q in c])),'not at Hays by 59h %.1f%%'%(100*np.mean([q[3] is None for q in c])),'median arrival',np.median([q[3] or 99 for q in c]).round(1))

    if D==3:
        k=np.random.default_rng(20261224).integers(n);r=R[k];import datetime as dt
        print('DICE seed 20261224 -> run',k,dt.datetime(1959,1,1)+dt.timedelta(hours=int(np.load('/tmp/work/ash/ax.npz')['t0'])*6+r[0]),'UTC')
        for dep in(2,4,6,8,10,12):print(dep,car(r[2],r[1],dep))
        for j in(0,4,8,11):print(names[j],'dark hour',np.where(r[1][j]>=.1)[0][:1],'mm at h6,8,10,12,18,24,36,48,59',r[2][j][[6,8,10,12,18,24,36,48,59]].round(1),'final',r[4][j].round(0))
