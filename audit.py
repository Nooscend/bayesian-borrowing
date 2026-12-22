import numpy as np,pandas as pd
from scipy.special import ndtr as F,ndtri as Q
from numpy.polynomial.legendre import leggauss
r=pd.read_csv('results.csv',keep_default_na=False).join(pd.read_csv('moments.csv'))
g,w=leggauss(36)
def verify(row):
 n,k,d=row.nC,row.k,row.drift
 b=list(range(-10,11))
 if row.method=='EB': b+=list((np.array([-1,1])*np.sqrt(1/k+1/n)-d)*np.sqrt(n))
 b=np.sort(b);x0=(np.diff(b)[:,None]*(g+1)/2+b[:-1,None]).flatten()
 wt=(np.diff(b)[:,None]*w/2).flatten()*np.exp(-x0*x0/2)/np.sqrt(2*np.pi)
 x=x0/np.sqrt(n)+d
 K=k
 if row.method=='EB': K=np.where(x*x>1/k+1/n,1/(x*x-1/n),k)
 m=x/(1+K/n); s=np.sqrt(.025+1/(n+K))
 def cut(q):return m+s*Q(q)
 if row.method=='Mixture':
  def lik(a):return np.exp(-.5*x*x/(1/a+1/n))/np.sqrt(1/a+1/n)
  W=4*lik(k)/(4*lik(k)+lik(1))
  m1=x*n/(n+1);s1=np.sqrt(.025+1/(n+1))
  def cut(q):
   a=m+s*Q(q);b=m1+s1*Q(q)
   lo=np.minimum(a,b);hi=np.maximum(a,b)
   for j in range(42):
    h=(lo+hi)/2;ok=W*F((h-m)/s)+(1-W)*F((h-m1)/s1)<q
    lo=np.where(ok,h,lo);hi=np.where(ok,hi,h)
   return h
 l,h=cut(.025),cut(getattr(row,"cutoff",.975))
 if row.method=='Mixture':m=W*m+(1-W)*m1
 def prob(t):return wt@F(t*np.sqrt(40))
 return np.array([prob(d-h),prob(d+.6-h),prob(d-l)-prob(d-h),wt@(d-m),np.sqrt(.025+wt@((d-m)**2))])
v=np.array([verify(a) for a in r.itertuples()])
print(np.max(abs(v-r[['ref_'+j for j in ['type1','power','coverage','bias','rmse']]].values),axis=0))
err=np.max(abs(v-r[['ref_'+j for j in ['type1','power','coverage','bias','rmse']]].values),axis=0)
assert max(err)<1e-6
a=pd.read_csv('calibrated.csv')
v=np.array([verify(x)[:2] for x in a.itertuples()])
err2=np.max(abs(v-a[['ref_type1','ref_power']].values),axis=0)
print('Calibrated max abs differences',err2)
assert max(err2)<1e-6
# Check global search on a finer independent mesh in x-space.
from scipy.optimize import minimize_scalar
def scan(row):
 n,k,q=row.nC,row.k,row.cutoff
 b=list(np.linspace(-3,3,25))
 if row.method=='EB':b+=list(np.array([-1,1])*np.sqrt(1/k+1/n))
 b=np.sort(b)
 x=(np.diff(b)[:,None]*(g+1)/2+b[:-1,None]).flatten()
 wt=(np.diff(b)[:,None]*w/2).flatten()
 K=1/np.maximum(1/k,x*x-1/n) if row.method=='EB' else k
 m=x*n/(n+K);s=np.sqrt(.025+1/(n+K));h=m+s*Q(q)
 if row.method=='Mixture':
  def marginal(k):return np.exp(-.5*x*x/(1/k+1/n))/np.sqrt(1/k+1/n)
  p=4*marginal(k)/(4*marginal(k)+marginal(1))
  left=x*0-9; right=-left
  for i in range(45):
   t=(left+right)/2
   yes=p*F((t-m)/s)+(1-p)*F((t-x*n/(n+1))/np.sqrt(.025+1/(n+1)))<q
   left=np.where(yes,t,left);right=np.where(yes,right,t)
  h=t
 def rate(d):return np.sum(wt*np.sqrt(n/(2*np.pi))*np.exp(-.5*n*(x-d)**2)*F((d-h)*np.sqrt(40)))
 ds=np.linspace(-row.width,row.width,round(2000*row.width)+1);z=np.array([rate(d) for d in ds])
 pts=[-row.width,row.width]+[minimize_scalar(lambda d:-rate(d),bounds=(ds[i-1],ds[i+1]),method='bounded').x for i in np.where(np.diff(np.sign(np.diff(z)))<0)[0]+1]
 d=max(pts,key=rate)
 return d,rate(d)
u=pd.read_csv('thresholds.csv')
u[['check_d','check_max']]=np.array([scan(x) for x in u.itertuples()])
print('Max deviation from 0.025',max(abs(u.check_max-.025)))
assert max(abs(u.check_max-.025))<1e-7
u.to_csv('audit.csv',index=False)
from types import SimpleNamespace
for t in pd.read_csv('breakpoints.csv').itertuples():
 z=SimpleNamespace(nC=25,k=15,method=t.method,drift=0,cutoff=t.cutoff)
 pow0=verify(z)[1]
 d,err=scan(t)
 assert abs(pow0-F(.6/np.sqrt(.065)-Q(.975)))<1e-7 and abs(err-.025)<1e-7
 print('Crossover',t.method, t.width, 'power',pow0,'max error',err)
assert len(u)==240 and len(a)==2640 and len(r)==572
