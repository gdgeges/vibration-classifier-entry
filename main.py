import json,math,os,sys
def M(a):
 a=sorted(a);n=len(a)
 return a[n//2]if n%2 else(a[n//2-1]+a[n//2])/2
def Q(s,p):return s[min(len(s)-1,max(0,int(p*len(s))))]
def SG(a):
 if len(a)<2:return 0.
 m=M(a);return 1.4826*M([abs(x-m)for x in a])
def split2(y):
 n=len(y)
 if n<4:return None
 sy=sorted(y);p=[0.]*(n+1);p2=[0.]*(n+1)
 for i,v in enumerate(sy):p[i+1]=p[i]+v;p2[i+1]=p2[i]+v*v
 tot=p2[n]-p[n]*p[n]/n;bw=None
 for k in range(1,n):
  s1=p[k];s2=p[n]-s1;w=(p2[k]-s1*s1/k)+(p2[n]-p2[k]-s2*s2/(n-k))
  if bw is None or w<bw[0]:bw=(w,k)
 w,k=bw;lo=p[k]/k;hi=(p[n]-p[k])/(n-k)
 if hi-lo<.42 or(tot>0 and w>.6*tot):return None
 th=(sy[k-1]+sy[k])/2
 return[v<th for v in y],hi-lo
def floormask(y,t):
 n=len(y)
 if n<4:return[False]*n,False
 r=split2(y)
 if r is None:return[False]*n,False
 mask,sep=r
 if sum(mask)>=10 and n-sum(mask)<3:return[False]*n,False
 lt=sorted(t[i]for i in range(n)if mask[i]);ht=sorted(t[i]for i in range(n)if not mask[i])
 if not lt or not ht:return mask,True
 lv=[y[i]for i in range(n)if mask[i]]
 sub=split2(lv)
 if sub and sub[1]>=.62:
  if sum(sub[0])>=3:
   sm=sub[0];nm=[False]*n;j=0
   for i in range(n):
    if mask[i]:nm[i]=sm[j];j+=1
   return nm,True
  pts=sorted((t[i],y[i])for i in range(n)if mask[i]);ml=M([q[1]for q in pts])
  ut=[q[0]for q in pts if q[1]>=ml]
  if len(ut)>=6 and M([ut[i+1]-ut[i]for i in range(len(ut)-1)])<=2.5:return[False]*n,False
 pre=Q(ht,.05)>Q(lt,.95);fec=sum(1 for x in lt if x<ht[0])/len(lt)
 if pre or fec>=.8:
  if pre and sep>=.8:
   sl=sorted(lv)
   if Q(sl,.75)-Q(sl,.25)<=.2:return mask,True
  pts=sorted((t[i],y[i])for i in range(n)if mask[i]);ml=M([q[1]for q in pts])
  ut=[q[0]for q in pts if q[1]>=ml]
  if len(ut)>=6 and M([ut[i+1]-ut[i]for i in range(len(ut)-1)])<=2.5:return[False]*n,False
  if pre and ht[-1]-ht[0]>=14:return[False]*n,False
 if sum(mask)>=15 and sum(mask)>=.55*n and sep<1:
  ts=[t[i]for i in range(n)if mask[i]]
  if ts[-1]-ts[0]>=.7*(t[-1]-t[0]):
   g=[ts[i+1]-ts[i]for i in range(len(ts)-1)]
   if g and M(g)<=2:return[False]*n,False
 return mask,True
def lowcls(t,low):
 n=len(t);ia=[False]*n;gl=[False]*n;pb=[None]*n;na=[None]*n;l=None
 for i in range(n):
  pb[i]=l
  if not low[i]:l=t[i]
 l=None
 for i in range(n-1,-1,-1):
  na[i]=l
  if not low[i]:l=t[i]
 for i in range(n):
  if low[i]:
   if pb[i]is not None and t[i]-pb[i]<=1.25 and na[i]is not None and na[i]-t[i]<=1.25:gl[i]=True
   else:ia[i]=True
 return ia,gl
def glitches(y,cand):
 idx=list(cand);rm=set()
 for _ in range(8):
  if len(idx)<5:break
  v=[y[i]for i in idx];th=max(.16,7.413*M([abs(v[k+1]-v[k])for k in range(len(v)-1)]))
  w=None;wd=0.
  for k in range(1,len(idx)-1):
   a,b,c=v[k-1],v[k],v[k+1];dev=abs(b-(a+c)/2)
   if dev>th and abs(c-a)<.6*dev and dev>wd:w=idx[k];wd=dev
  if w is None:break
  rm.add(w);idx.remove(w)
 return rm
class G:
 def __init__(s,t,y):
  n=len(t);s.n=n;s.sy=[0.]*(n+1);s.yy=[0.]*(n+1);s.st=[0.]*(n+1);s.tt=[0.]*(n+1);s.ty=[0.]*(n+1)
  for i in range(n):
   a,b=t[i],y[i];s.sy[i+1]=s.sy[i]+b;s.yy[i+1]=s.yy[i]+b*b;s.st[i+1]=s.st[i]+a;s.tt[i+1]=s.tt[i]+a*a;s.ty[i+1]=s.ty[i]+a*b
 def sc(s,a,b):
  n=b-a
  if n<=0:return 0.
  u=s.sy[b]-s.sy[a];r=(s.yy[b]-s.yy[a])-u*u/n
  return r if r>0 else 0.
 def sl(s,a,b):
  n=b-a
  if n<3:return s.sc(a,b)
  sx=s.st[b]-s.st[a];sy=s.sy[b]-s.sy[a];sxx=s.tt[b]-s.tt[a];sxy=s.ty[b]-s.ty[a];syy=s.yy[b]-s.yy[a]
  d=n*sxx-sx*sx
  if d<=1e-12:return s.sc(a,b)
  p=(n*sxy-sx*sy)/d;q=(sy-p*sx)/n;r=syy-q*sy-p*sxy
  return r if r>0 else 0.
 def ln(s,a,b):
  n=b-a;sx=s.st[b]-s.st[a];sy=s.sy[b]-s.sy[a];sxx=s.tt[b]-s.tt[a];sxy=s.ty[b]-s.ty[a]
  d=n*sxx-sx*sx
  if d<=1e-12:return 0.,sy/n
  p=(n*sxy-sx*sy)/d;return p,(sy-p*sx)/n
def cross(lt,lv):
 o={}
 if len(lv)<6:return o
 l0=M(lv[:max(2,len(lv)//5)]);l1=M(lv[-3:]);d=l1-l0
 if d<=0:return o
 for p in(.1,.25,.5,.75,.9):
  tg=l0+p*d
  for i in range(1,len(lv)):
   if lv[i]>=tg and lv[i-1]<tg:
    f=(tg-lv[i-1])/max(1e-9,lv[i]-lv[i-1]);o[p]=lt[i-1]+f*(lt[i]-lt[i-1]);break
 return o
def scx(cr):
 def ratio(g,p1,p2,p3):
  a=p1**(1/g);b=p2**(1/g);c=p3**(1/g)
  return None if b-a<=1e-12 else(c-b)/(b-a)
 taus=[]
 for p1,p2,p3 in((.25,.5,.75),(.1,.5,.9),(.1,.25,.5),(.5,.75,.9)):
  if not(p1 in cr and p2 in cr and p3 in cr):continue
  t1,t2,t3=cr[p1],cr[p2],cr[p3]
  if not(t1<t2<t3):continue
  R=(t3-t2)/(t2-t1);lo,hi=.35,3.5;rl=ratio(lo,p1,p2,p3);rh=ratio(hi,p1,p2,p3)
  if rl is None or rh is None:continue
  if R>=rl:g=lo
  elif R<=rh:g=hi
  else:
   for _ in range(40):
    md=(lo+hi)/2;rm=ratio(md,p1,p2,p3)
    if rm is None:break
    if rm>R:lo=md
    else:hi=md
   g=(lo+hi)/2
  dur=(t2-t1)/(p2**(1/g)-p1**(1/g));taus.append(t1-dur*p1**(1/g))
 return M(taus)if taus else None
def hockey(ft,vals,l0):
 n=len(ft)
 if n<14:return None
 Sw=[0.]*(n+1);Swt=[0.]*(n+1);Sww=[0.]*(n+1);St=[0.]*(n+1);Stt=[0.]*(n+1);pre=[0.]*(n+1)
 for i in range(n):
  w=vals[i]-l0;Sw[i+1]=Sw[i]+w;Swt[i+1]=Swt[i]+w*ft[i];Sww[i+1]=Sww[i]+w*w;St[i+1]=St[i]+ft[i];Stt[i+1]=Stt[i]+ft[i]*ft[i];pre[i+1]=pre[i]+w*w
 best=None;js=1 if n<=3000 else n//1500
 for j in range(6,n-6,js):
  tau=ft[j]
  if ft[-1]-tau<10:continue
  c=n-j;sw=Sw[n]-Sw[j];swt=Swt[n]-Swt[j];sww=Sww[n]-Sww[j];st=St[n]-St[j];stt=Stt[n]-Stt[j]
  num=swt-tau*sw;den=stt-2*tau*st+c*tau*tau
  if den<c*4 or num<=0:continue
  s=num/den;sse=pre[j]+sww-s*num
  if best is None or sse<best[0]:best=(sse,tau)
 return best[1]if best else None
def depart(ft,fv,sig):
 m=len(ft)
 if m<12:return None
 lv=M(fv[:max(6,m//4)])
 if lv<=0:return None
 thr=lv*(1+max(.2,6.909*sig));w=8;ist=1 if m<=3000 else m//3000
 for i in range(4,m-3,ist):
  w1=M(fv[i:i+w])
  if w1<=thr:continue
  w2=M(fv[i+w:i+2*w])if i+w<m else w1
  if w2>thr:return(ft[i-1]+ft[i])/2
 return None
def shapefit(lt,ll,ft):
 n=len(lt)
 if n<12:return None
 if n>160:
  st=(n+159)//160;ix=list(range(0,n,st))
  if ix[-1]!=n-1:ix.append(n-1)
  lt=[lt[i]for i in ix];ll=[ll[i]for i in ix];n=len(lt)
 T=lt[-1];taus=[x for x in ft if lt[0]<x and T-x>=8]
 if len(taus)>160:taus=taus[::(len(taus)+159)//160]
 if not taus:return None
 best=None
 for tau in taus:
  dur=T-tau;pre=[ll[i]for i in range(n)if lt[i]<tau]
  if len(pre)<3:continue
  l0=M(pre);ps=sum((ll[i]-l0)**2 for i in range(n)if lt[i]<tau)
  for g in(.5,.8,1,1.3,1.6,2,2.5):
   num=0.;den=0.
   for i in range(n):
    if lt[i]>=tau:
     u=((lt[i]-tau)/dur)**g;num+=u*(ll[i]-l0);den+=u*u
   if den<=1e-9:continue
   D=num/den
   if D<=.03:continue
   sse=ps
   for i in range(n):
    if lt[i]>=tau:
     u=((lt[i]-tau)/dur)**g;r=ll[i]-l0-D*u;sse+=r*r
   if best is None or sse<best[0]:best=(sse,tau)
 return best[1]if best else None
def shapefit2(lt,ll,ft):
 n=len(lt)
 if n<12:return None
 if n>64:
  st=(n+63)//64;ix=list(range(0,n,st))
  if ix[-1]!=n-1:ix.append(n-1)
  lt=[lt[i]for i in ix];ll=[ll[i]for i in ix];n=len(lt)
 T=lt[-1];taus=[x for x in ft if lt[0]<x and T-x>=8]
 if len(taus)>96:taus=taus[::(len(taus)+95)//96]
 if not taus:return None
 best=None
 for tau in taus:
  dur=T-tau;pre=[ll[i]for i in range(n)if lt[i]<tau]
  if len(pre)<3:continue
  for g in(.5,.8,1,1.3,1.6,2,2.5):
   S=[0.]*9;Sy=[0.]*3
   for i in range(n):
    x=lt[i]-tau;u=((lt[i]-tau)/dur)**g if lt[i]>=tau else 0.
    bs=(1.,x,u);yi=ll[i]
    for a in range(3):
     Sy[a]+=bs[a]*yi
     for b in range(3):S[a*3+b]+=bs[a]*bs[b]
   A=[[S[0],S[1],S[2],Sy[0]],[S[3],S[4],S[5],Sy[1]],[S[6],S[7],S[8],Sy[2]]];ok=True
   for c in range(3):
    pv=max(range(c,3),key=lambda r:abs(A[r][c]))
    if abs(A[pv][c])<1e-12:ok=False;break
    A[c],A[pv]=A[pv],A[c]
    for r in range(3):
     if r!=c:
      f=A[r][c]/A[c][c]
      for cc in range(c,4):A[r][cc]-=f*A[c][cc]
   if not ok:continue
   cf=[A[i][3]/A[i][i]for i in range(3)]
   if cf[2]<=.03:continue
   sse=0.
   for i in range(n):
    x=lt[i]-tau;u=((lt[i]-tau)/dur)**g if lt[i]>=tau else 0.
    r=ll[i]-(cf[0]+cf[1]*x+cf[2]*u);sse+=r*r
   if best is None or sse<best[0]:best=(sse,tau)
 return best[1]if best else None
def rise_onset(ft,fy,fv,sig):
 m=len(ft);ests=[];w=7;stp=3
 if m>3600:stp=max(3,(m-w)//1200)
 lt=[];ll=[];lr=[]
 for s in range(0,m-w+1,stp):
  lt.append(M(ft[s:s+w]));ll.append(M(fy[s:s+w]));lr.append(M(fv[s:s+w]))
 cg=cross(lt,ll);cw=cross(lt,lr)
 if .1 in cg and .9 in cg:ests.append(cg[.1]-(cg[.9]-cg[.1])/8)
 if .25 in cg and .75 in cg:ests.append(cg[.25]-(cg[.75]-cg[.25])/2)
 if .25 in cw:ests.append(cw[.25])
 if .1 in cw:ests.append(cw[.1])
 for cr in(cg,cw):
  x=scx(cr)
  if x is not None:ests.append(x)
 for vals,yy in((fv,fv),(fy,fy)):
  hk=hockey(ft,vals,M(yy[:max(6,m//3)]))
  if hk is not None:ests.append(hk)
 dp=depart(ft,fv,sig)
 if dp is not None:ests.append(dp)
 ests=[e for e in ests if ft[0]-2<=e<=ft[-1]]
 if ests:
  base=M(ests);sf2=shapefit2(lt,ll,ft)
  if sf2 is not None and abs(sf2-base)<=10:return base*.25+sf2*.75
  sf=shapefit(lt,ll,ft)
  if sf is not None and abs(sf-base)<=10:return(base+sf)/2
  return base
 es2=[];kst=1 if m<=6000 else m//6000
 for vals in(fv,fy):
  g=G(ft,vals);tc=g.sc(0,m);bk=-1;bg=-1.
  for k in range(6,m-6,kst):
   gg=tc-g.sc(0,k)-g.sl(k,m)
   if gg>bg:bg,bk=gg,k
  if bk>0:
   p,ic=g.ln(bk,m)
   if p>0:
    x=(M(vals[:bk])-ic)/p
    if ft[0]-5<=x<=ft[-1]:es2.append(x)
 return M(es2)if es2 else None
def rule_c(at,ft,fy,sig):
 m=len(ft)
 if m<8:return False
 cut=max(6,int(.7*m));base=M(fy[:cut]);thr=base+max(.09,3.5*sig);L=0
 while L<m and fy[m-1-L]>thr:L+=1
 if L<2 or L>5:return False
 tail=fy[m-L:];head=fy[:m-L]
 if not head:return False
 if M(head)>base+max(.05,2*sig):return False
 if max(head)>=M(tail)-.03:return False
 gap=ft[m-L]-ft[m-L-1]if m-L>=1 else 0.
 if gap>=7 and tail[-1]<tail[0]-.05:return False
 fe=ft[m-L];pre=[x for x in at if x<fe]
 if not pre:return False
 return at[-1]-(pre[-1]+fe)/2<7
def solve(tr,vr):
 try:
  ps=[]
  for a,b in zip(tr,vr):
   a=float(a);b=float(b)
   if math.isfinite(a) and math.isfinite(b):ps.append((a,b))
 except Exception:return'no_change',None
 if not ps:return'insufficient_data',None
 ps.sort();ts=[];vs=[]
 for a,b in ps:
  if ts and a==ts[-1]:continue
  ts.append(a);vs.append(b)
 l,o=impl(ts,vs)
 if o is not None and not math.isfinite(o):return'no_change',None
 return l,o
def impl(t,v):
 n=len(t);y=[math.log10(x)if x>0 else-6.0 for x in v]
 low,hl=floormask(y,t)
 if hl:ia,lg=lowcls(t,low)
 else:ia=[False]*n;lg=[False]*n
 at=[t[i]for i in range(n)if not ia[i]]
 if len(at)<15 or at[-1]-at[0]<14:return'insufficient_data',None
 cand=[i for i in range(n)if not ia[i]and not lg[i]]
 gl=glitches(y,cand);fi=[i for i in cand if i not in gl]
 ft=[t[i]for i in fi];fy=[y[i]for i in fi];fv=[float(v[i])for i in fi];m=len(ft)
 if m<10:return'no_change',None
 g=G(ft,fy)
 df=[fy[i+1]-fy[i]for i in range(m-1)if ft[i+1]-ft[i]<=3]
 if len(df)<4:df=[fy[i+1]-fy[i]for i in range(m-1)]
 sig=SG(df)/math.sqrt(2)if df else.05
 if sig<.008:sig=.008
 logm=math.log(max(m,3))
 def conf(on):
  pre=[x for x in at if x<on];post=[x for x in at if x>=on]
  return len(pre)>=6 and pre[-1]-pre[0]>=10 and len(post)>=7 and post[-1]-post[0]>=14 if pre and post else False
 tot=g.sc(0,m);ks=1 if m<=6000 else m//6000;kS=-1;gS=-1.;kR=-1;gR=-1.
 for k in range(6,m-6,ks):
  gg=tot-g.sc(0,k)-g.sc(k,m)
  if gg>gS:gS,kS=gg,k
  gg=tot-g.sc(0,k)-g.sl(k,m)
  if gg>gR:gR,kR=gg,k
 step=None
 if kS>0:
  k=kS;ps=sorted(fy[:k]);qs=sorted(fy[k:]);pm=M(fy[:k]);qm=M(fy[k:])
  jump=M([Q(qs,p)-Q(ps,p)for p in(.25,.5,.75)])
  gap=ft[k]-ft[k-1];jf=max(.04,1.2*sig)if gap<=10 else max(.08,2*sig)
  se=sig*math.sqrt(1/k+1/(m-k));z=jump/se if se>0 else 0.
  lj=M(fy[k:k+10])-M(fy[max(0,k-10):k])
  t3=fy[k+2*(m-k)//3:]if m-k>=3 else fy[k:]
  per=M(t3)-pm if t3 else 0.
  fb=sum(1 for x in fy[k+3:]if x<pm+.35*jump)/max(1,m-k-3)
  if jump>=jf and z>=5.5 and gS>=5*sig*sig*logm and lj>=.35*jump and per>=.55*jump and fb<=.3:
   thr=pm+.2*jump;j=k-1
   while j>=1 and fy[j]>thr:j-=1
   on=(ft[j]+ft[j+1])/2 if j+1<m and fy[j]<=thr else(ft[k-1]+ft[k])/2
   step=(on,jump)
 rise=None;sser=None
 if kR>0:
  k=kR;p,ic=g.ln(k,m);tr=p*(ft[-1]-ft[k]);half=k+(m-k)//2
  mh1=M(fy[k:half])if half>k else M(fy[:k]);mh2=M(fy[half:])
  if p>0 and tr>=max(.07,4*sig)and g.sl(k,m)<=.75*g.sc(k,m)and mh2-mh1>=.25*tr:rise=(k,tr);sser=g.sc(0,k)+g.sl(k,m)
 wk=None
 if kR>0:
  p3,_=g.ln(kR,m);tr3=p3*(ft[-1]-ft[kR])
  if p3>0 and tr3>=max(.07,2.5*sig)and g.sl(kR,m)<=.85*g.sc(kR,m):wk=(g.sc(0,kR)+g.sl(kR,m),ft[kR])
 if rise is None:
  q=max(6,m//4);llo=M(fy[:q]);lhi=M(fy[m-q:]);p2,_=g.ln(m//2,m)
  if lhi-llo>=max(.12,5*sig)and p2>0:rise=(kS if kS>0 else m//2,lhi-llo)
 spike=None;ck=[]
 if kS>0:ck.append(kS)
 W=[M(fy[j:j+5])for j in range(m-4)];sc=[]
 for i in range(5,m-5):
  s=W[i]-W[i-5]
  if s>max(.08,3*sig):sc.append((s,i))
 sc.sort(reverse=True)
 for s,i in sc:
  if all(abs(i-j)>6 for j in ck):ck.append(i)
  if len(ck)>=5:break
 nb={x+d for x in ck for d in(1,2)}
 ck=[x+d for x in ck for d in(0,1,2)][:14]
 st2=1;scn=set()
 if m<=3000:
  st2=1 if m<=600 else m//600
  scn={x for x in range(4,m-5,st2)}-set(ck)
 bs=None
 for k1 in ck+sorted(scn):
  if k1<4 or k1>m-6:continue
  b2=g.sc(k1,m);k2l=m-3
  for kk in range(k1+2,m-3):
   if ft[kk]-ft[k1]>30:k2l=kk;break
  k2=-1;g2=-1.
  for kk in range(k1+2,k2l+1,st2 if k1 in scn else 1):
   gg=b2-g.sc(k1,kk)-g.sc(kk,m)
   if gg>g2:g2,k2=gg,kk
  if k2<0:continue
  pm=M(fy[:k1]);wm=M(fy[k1:k2]);tm=M(fy[k2:]);jump=wm-pm;rec=abs(tm-pm)
  wsp=ft[k2-1]-ft[k1];gb=ft[k1]-ft[k1-1]if k1>=1 else 0.;wv=fy[k1:k2]
  trans=gb>=5 and len(wv)>=2 and wv[-1]<wv[0]-.08 and M(wv[:max(1,len(wv)//2)])>=M(wv[len(wv)//2:])
  if jump>=max(.2 if k1 in nb else .15,1.5*sig)and rec<=max(.45*jump,.05)and wsp>=1 and(k2-k1>=3 or wsp>=1.5)and g2>=4*sig*sig*logm and not trans:
   pk=None
   for j in range(k1,m):
    if ft[j]-ft[k1]>=8:break
    if j+2<m and ft[j+2]-ft[k1]<8:
     c=M(fy[j:j+3]);pk=c if pk is None else max(pk,c)
   ok2=(wsp<=10 if k1 not in scn else(pk is not None and wsp<=10 and pk-pm>=1.15*jump))
   if ok2 and(bs is None or g2>bs[0]):bs=(g2,k1,k2,jump)
  elif k1 not in scn:
   k2s=k1+3
   while k2s<m and ft[k2s]-ft[k1]<4:k2s+=1
   if k2s<m:
    pk=None
    for j in range(k1,m):
     if ft[j]-ft[k1]>=8:break
     if j+2<m and ft[j+2]-ft[k1]<8:
      c=M(fy[j:j+3]);pk=c if pk is None else max(pk,c)
    if pk is not None:
     jumps=M(fy[k1:k2s])-pm
     h20=[fy[i] for i in range(m)if ft[i]-ft[k1]>=20]
     h30=[fy[i] for i in range(m)if ft[i]-ft[k1]>=30]
     wvs=fy[k1:k2s]
     trs=gb>=5 and len(wvs)>=2 and wvs[-1]<wvs[0]-.08 and M(wvs[:max(1,len(wvs)//2)])>=M(wvs[len(wvs)//2:])
     jpk=pk-pm
     rep=sum(1 for i in range(m)if(ft[i]<ft[k1]-10 or ft[i]>ft[k1]+30)and fy[i]>=pm+.5*jpk)
     stp=step is not None and abs(ft[k1]-step[0])<=5
     if jpk>=max(.15,2*sig)and len(h20)>=3 and len(h30)>=3 and abs(M(h20)-pm)<=max(.05,2*sig)and abs(M(h30)-pm)<=max(.08,3*sig)and ft[k2s-1]-ft[k1]>=1 and not trs and not stp and rep<=6:
      if bs is None or g2>bs[0]:bs=(g2,k1,k2s,jumps)
 if bs is not None:
  _,k1,k2,jump=bs;pm=M(fy[:k1]);thr=pm+.3*jump;e=k1
  while e<k2 and fy[e]<=thr:e+=1
  if e<k2:spike=((ft[e-1]+ft[e])/2 if e>=1 else ft[e],jump,pm)
 ch=None
 if spike is not None:ch=('spike_recovery',spike[0],spike[2],spike[1])
 elif step is not None:
  k=kS;post=fy[k:];th3=max(1,len(post)//3)
  climb=M(post[-th3:])-M(post[:th3])
  pp,_=g.ln(k,m);risy=climb>=.35*step[1]or(pp*(ft[-1]-ft[k])>=max(.5*step[1],4*sig)and climb>=.2*step[1])or(sser is not None and sser<=.97*(g.sc(0,k)+g.sc(k,m))and ft[k]-ft[rise[0]]>=5)or(wk is not None and wk[0]<=.97*(g.sc(0,k)+g.sc(k,m))and ft[k]-wk[1]>=5);on=None
  if risy:
   on=rise_onset(ft,fy,fv,sig)
   if on is not None and on<ft[k]-.55*(ft[-1]-ft[0]):risy=False;on=None
  if risy:ch=('sustained_rise',on if on is not None else step[0],M(fy[:k]),step[1])
  else:ch=('step_stable',step[0],M(fy[:k]),step[1])
 elif rise is not None:
  on=rise_onset(ft,fy,fv,sig)
  if on is not None and on<ft[rise[0]]-.55*(ft[-1]-ft[0]):ch=None
  else:ch=('sustained_rise',on if on is not None else ft[rise[0]],M(fy[:max(6,m//4)]),rise[1])
 if ch is not None:
  lab,on,pmc,jc=ch;on=min(max(on,t[0]),t[-1])
  ep=sum(1 for j in range(m)if ft[j]>=on and fy[j]>=pmc+.4*jc)
  if lab=='spike_recovery'or ep>=5:
   if lab!='spike_recovery' and rule_c(at,ft,fy,sig):return'insufficient_data',None
   if conf(on):return lab,on
   pre=[x for x in at if x<on];post=[x for x in at if x>=on]
   if pre and post and len(pre)>=6 and pre[-1]-pre[0]>=10 and len(post)>=6 and post[-1]-post[0]>=7:return lab,on
  if rule_c(at,ft,fy,sig):return'insufficient_data',None
  return'no_change',None
 if rule_c(at,ft,fy,sig):return'insufficient_data',None
 return'no_change',None
def main():
 idir=os.environ.get('MAKEFUN_INPUT_DIR','/input');odir=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 try:names=sorted(os.listdir(idir))
 except OSError:return 0
 os.makedirs(odir,exist_ok=True)
 for nm in names:
  if not nm.endswith('.in'):continue
  try:
   tx=open(os.path.join(idir,nm),encoding='utf-8').read()
   try:d=json.loads(tx)
   except ValueError:d=json.loads(tx.splitlines()[0]if tx.splitlines()else'')
   lab,on=solve(d['timestamps'],d['values'])
  except Exception:lab,on='no_change',None
  open(os.path.join(odir,nm[:-3]+'.out'),'w',encoding='utf-8').write(json.dumps({'label':lab,'onset_time':on})+'\n')
 return 0
if __name__=='__main__':sys.exit(main())
