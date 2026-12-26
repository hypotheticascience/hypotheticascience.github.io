"""Ash simulation for Episode 2. One continuous source over 3 years of ERA5 winds (2019-2021):
an eruption starting at hour d uses only ash released at or after d, so one pass gives every start date.
ASSUMED: 330 km3 dense-rock ash (Mastin 2014) at 2500 kg/m3, evenly over DAYS; umbrella layer 14-20 km;
radial speed from R=(3 lam N Q/2pi)^(1/3) t^(2/3); Q = C k^.5 M^.75 / N^.625 (constants not re-checked
against the paper); grain mix below; standard atmosphere; no rain, no turbulence, no vertical wind."""
import sys,numpy as np,numba as nb,math,time
DAYS=float(sys.argv[1]);part=int(sys.argv[2]);nparts=int(sys.argv[3]);NP=int(sys.argv[4]);out=sys.argv[5]
W=np.load('/tmp/work/ash/w.npy',mmap_mode='r');ax=np.load('/tmp/work/ash/ax.npz')
M=330e9*2500/(DAYS*86400);Q=8700*.1**.5*M**.75/.02**.625;C=(3*.2*.02*Q/(2*math.pi))**(1/3);K=2/3*C**1.5
P=np.array([50,100,150,200,250,300,400,500,600,700,850,925,1000.])
H=np.array([20.6,16.2,13.6,11.8,10.4,9.2,7.2,5.6,4.2,3.0,1.46,.76,.11])*1e3
D=np.array([2,1,.5,.25,.2,.125,.063])*1e-3; RHO=np.array([1000,1200,1800,2300,600,2400,2500.]);F=np.array([.05,.1,.15,.15,.35,.12,.08])
zz=np.arange(0,21000,250.)
T=np.where(zz<11000,288.15-.0065*zz,216.65);p=np.where(zz<11000,101325*(T/288.15)**5.256,22632*np.exp(-(zz-11000)/6341.6));ra=p/(287*T);mu=1.458e-6*T**1.5/(T+110.4)
VS=np.zeros((len(D),len(zz)))
for i in range(len(D)):
    v=np.full(len(zz),1.)
    for _ in range(200):
        Re=np.maximum(ra*v*D[i]/mu,1e-6);cd=24/Re*(1+.15*Re**.687)*1.3+.44*(Re>1000)
        v=.5*v+.5*np.sqrt(4*9.81*D[i]*RHO[i]/(3*cd*ra))
    VS[i]=v
f=np.linspace(0,1,12)
PT=np.array([[39.74-f_*.86,-104.99+f_*5.66] for f_ in f]+[[45.78,-108.5],[42.85,-106.3],[40.76,-111.9],[44.98,-93.27],[41.59,-93.62],[40.71,-74.0],[45.5,-122.7],[39.1,-94.58]])
AGE=60; RAD=60.
@nb.njit(fastmath=True)
def go(W,H,VS,K,PT,h0,h1,NP,cum,lo0,la0,nt,seed):
    np.random.seed(seed);np_=len(PT)
    air=np.zeros((np_,h1-h0+100,AGE),np.float32)
    ol=[(0,0,0)];ol.pop();R2=RAD*RAD
    for hr in range(h0,h1):
        for q in range(NP):
            r=np.random.random();c=0
            while cum[c]<r:c+=1
            a=np.random.random()*6.283185;d=np.random.random()**.5*15.
            la=44.43+math.cos(a)*d/111.;lo=-110.67+math.sin(a)*d/79.;z=14000+6000*np.random.random();t=hr+np.random.random()
            dt=.5
            for s in range(240):
                ti=t/6;i0=int(ti)
                if i0+1>=nt or z<=300:break
                w=ti-i0
                x=(lo+360-lo0)/1.5;y=(la-la0)/1.5
                if x<0 or y<0 or x>=52.9 or y>=28.9:break
                a0=int(x);b0=int(y);px=x-a0;py=y-b0
                l=0
                while l<11 and H[l+1]>z:l+=1
                g=(z-H[l+1])/(H[l]-H[l+1]);g=min(max(g,0.),1.)
                u=0.;v=0.
                for m in range(2):
                    wt=w if m else 1-w
                    for n in range(2):
                        wl=g if n==0 else 1-g
                        k=wt*wl
                        for e in range(2):
                            for o in range(2):
                                ww=k*(px if e else 1-px)*(py if o else 1-py)
                                u+=ww*W[i0+m,0,l+n,a0+e,b0+o];v+=ww*W[i0+m,1,l+n,a0+e,b0+o]
                cl=math.cos(la*.0174533)
                if z>13000:
                    dy=(la-44.43)*111e3;dx=(lo+110.67)*111e3*cl;R=max(math.hypot(dx,dy),15e3);sp=K/math.sqrt(R)
                    u+=sp*dx/R;v+=sp*dy/R
                la+=v*dt*3600/111e3;lo+=u*dt*3600/(111e3*cl);z-=VS[c,min(int(max(z,0)/250),83)]*dt*3600;t+=dt
                ih=int(t);age=ih-hr
                gone=z<=300
                if age<AGE or gone:
                    for j in range(np_):
                        dy=(la-PT[j,0])*111.
                        if abs(dy)<RAD:
                            dx=(lo-PT[j,1])*111.*cl
                            if dx*dx+dy*dy<R2:
                                if gone:ol.append((j,hr,ih))
                                elif age<AGE and s%2==0:air[j,ih-h0,age]+=1
                if gone:break
    return air,ol
nh=26304-24*40;s=nh//nparts;h0=part*s;h1=h0+s+ (24*32 if DAYS>=0 else 0)
t0=time.time()
w=np.ascontiguousarray(W[h0//6:h1//6+40]).astype(np.float32);off=h0//6*6
air,ol=go(w,H,VS,K,PT,h0-off,h1-off,NP,np.cumsum(F)/F.sum(),220.5,21.,len(w),part)
m=M*3600/NP/(math.pi*(RAD*1e3)**2)  # kg/m2 per particle
np.savez_compressed(out,air=air,dep=np.array(ol,np.int32),h0=h0,h1=h1,own=s,m=m,PT=PT)
print(DAYS,part,f"M={M:.1e} Q={Q:.1e} kg/m2 per particle {m:.3f} VS0 {VS[:,0].round(2)} dep {len(ol)} {time.time()-t0:.0f}s")
