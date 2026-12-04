# Robust trend, step, spike and insufficient-data classification.
import json,math,os,statistics as st
def med(a):return st.median(a)
def solve(t,v):
 y=[math.log(x) for x in v];s=sorted(y);bg=0;bi=0
 for i in range(len(s)-1):
  if s[i+1]-s[i]>bg:bg=s[i+1]-s[i];bi=i
 thr=(s[bi]+s[bi+1])/2 if bg>.4 and bi+1<=.7*len(s) else med(y)-.69
 p=[(a,b) for a,b in zip(t,y) if b>thr]
 if p and t[0]<p[0][0]:
  pre=[(a,b) for a,b in zip(t,y) if b<=thr and a<p[0][0]]
  if len(pre)>=6 and pre[-1][0]-pre[0][0]>=10 and p[-1][0]-p[0][0]>=14 and med([b for a,b in p])-med([b for a,b in pre])<2.2:
   p=[(a,b) for a,b in zip(t,y) if b>med(y)-2.5]
 if len(p)<15 or p[-1][0]-p[0][0]<14:return'insufficient_data',None
 q=[]
 for i,(a,b) in enumerate(p):
  if 0<i<len(p)-1 and abs(b-p[i-1][1])>.55 and abs(b-p[i+1][1])>.55 and abs(p[i-1][1]-p[i+1][1])<.3:continue
  q.append((a,b))
 p=q
 if len(p)>2 and abs(p[-1][1]-med([b for a,b in p[-4:-1]]))>.55:p=p[:-1]
 if len(p)>2 and abs(p[0][1]-med([b for a,b in p[1:4]]))>.55:p=p[1:]
 for k in range(2,6):
  if len(p)>k+6:
   tail,pre=p[-k:],p[:-k];base=med([b for a,b in pre[-20:]]);h=len(pre)//2
   if all(b>base+.3 for a,b in tail) and p[-1][0]-(pre[-1][0]+tail[0][0])/2<7 and abs(med([b for a,b in pre[h:]])-med([b for a,b in pre[:h]]))<.25:
    return'insufficient_data',None
 m=len(p);B=min(m,160);bins=[]
 for i in range(B):
  g=p[i*m//B:(i+1)*m//B];bins.append((med([a for a,b in g]),med([b for a,b in g]),len(g)))
 T=[a for a,b,w in bins];Y=[b for a,b,w in bins];W=[w for a,b,w in bins]
 def pref(f):
  o=[0]
  for a,b,w in bins:o.append(o[-1]+f(a,b,w))
  return o
 PW=pref(lambda a,b,w:w);PY=pref(lambda a,b,w:w*b);PYY=pref(lambda a,b,w:w*b*b)
 def seg(i,j):
  w=PW[j]-PW[i];s=PY[j]-PY[i];return PYY[j]-PYY[i]-s*s/w,s/w
 sse0,_=seg(0,B);best={}
 bs=(1e18,None)
 for i in range(3,B-2):
  s1,m1=seg(0,i);s2,m2=seg(i,B)
  if m2-m1>.12 and s1+s2<bs[0]:bs=(s1+s2,(i,m2-m1))
 best['step_stable']=bs;bs=(1e18,None)
 for i in range(3,B-4):
  for j in range(i+2,B-1):
   si,mi=seg(i,j);w=PW[B]-PW[j]+PW[i];s=PY[B]-PY[j]+PY[i];so=PYY[B]-PYY[j]+PYY[i]-s*s/w
   if mi-s/w>.18 and si+so<bs[0]:bs=(si+so,(i,j,mi-s/w))
 best['spike_recovery']=bs;bs=(1e18,None)
 for i in range(2,B-3):
  for pp in(.6,1,1.6):
   o=T[i];xs=[max(0,a-o)**pp for a in T];a=med(Y[:i+1])
   sxx=sum(w*x*x for w,x in zip(W,xs));sxy=sum(w*x*(b-a) for w,x,b in zip(W,xs,Y))
   if sxx<=0:continue
   b=sxy/sxx
   if b<=0:continue
   sse=sum(w*(b2-a-b*x)**2 for w,x,b2 in zip(W,xs,Y));eff=b*(T[-1]-o)**pp
   if eff>.18 and sse<bs[0]:bs=(sse,(i,eff,b,pp))
 best['sustained_rise']=bs
 def score(sse,k):return B*math.log(max(sse,1e-9)/B)+k*6
 cand=[('no_change',score(sse0,1),None)]
 for lab,k in[('step_stable',3),('spike_recovery',4),('sustained_rise',3)]:
  sse,info=best[lab]
  if info:cand.append((lab,score(sse,k),info))
 cand.sort(key=lambda x:x[1]);lab,sc,info=cand[0]
 if lab!='no_change' and cand[1][0]=='no_change' and sc>cand[1][1]-4:lab,info='no_change',None
 onset=None
 if lab in('step_stable','spike_recovery'):onset=T[info[0]]
 elif lab=='sustained_rise':
  base=med(Y[:info[0]+1]);end=med(Y[-max(3,B//10):]);thr2=base+max(.06,.12*(end-base));onset=T[info[0]]
  for i in range(max(2,info[0]-5),B-2):
   if med(Y[i:i+3])>thr2:onset=T[i];break
 return lab,onset
I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
os.makedirs(O,exist_ok=True)
for f in sorted(os.listdir(I)):
 if f.endswith('.in'):
  d=json.load(open(os.path.join(I,f)));lab,on=solve(d['timestamps'],d['values'])
  json.dump({'label':lab,'onset_time':on},open(os.path.join(O,f[:-3]+'.out'),'w'))
