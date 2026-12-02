import json, math, statistics

def med(x): return statistics.median(x)

class Prefix:
    def __init__(self, arr):
        self.p=[0.0]
        for x in arr: self.p.append(self.p[-1]+x)
    def sum(self,i,j): return self.p[j]-self.p[i]

def detect_floor(t, v):
    sv = sorted(set(v))
    best=None
    for a,b in zip(sv, sv[1:]):
        if a>0:
            r=b/a
            if best is None or r>best[0]: best=(r,a,b)
    if not best or best[0] < 2.2: return [True]*len(v)
    r,a,b = best
    low=[x<=a for x in v]
    med_low=med([x for x,l in zip(v,low) if l]); med_high=med([x for x,l in zip(v,low) if not l])
    if med_high/med_low < 6.0: return [True]*len(v)
    if sum(low[-8:])>=7 and any(not l for l in low[:-8]):
        # all-active only when the high readings are one bounded excursion in a
        # low-baseline series (a spike), not when they are the series' regime
        hi_idx=[i for i,l in enumerate(low) if not l]
        if len(hi_idx)<=0.4*len(v) and hi_idx and hi_idx[-1]-hi_idx[0]<=0.5*len(v):
            return [True]*len(v)
        return [not l for l in low]
    # a modest-ratio low block filling the whole prefix that could serve as a
    # pre-change regime (>=6 readings spanning >=10 days) is a regime, not floor
    idx=[i for i,l in enumerate(low) if l]
    if med_high/med_low < 10.0 and idx==list(range(len(idx))) and len(idx)>=6 and t[idx[-1]]-t[idx[0]]>=10:
        return [True]*len(v)
    return [not l for l in low]

def remove_glitches(t, v):
    n=len(v); keep=[True]*n
    if n<3: return keep
    y=[math.log10(x) for x in v]
    for i in range(1,n-1):
        d1=y[i]-y[i-1]; d2=y[i]-y[i+1]; dn=y[i+1]-y[i-1]
        if abs(dn)<0.18 and abs(d1)>0.32 and abs(d2)>0.32 and (d1>0)==(d2>0):
            keep[i]=False
    return keep

def remove_transients(ct, cy):
    m=len(ct); keep=[True]*m
    if m<12: return keep
    gaps=[ct[i+1]-ct[i] for i in range(m-1)]
    med_gap=med([g for g in gaps if g>0]) if gaps else 1.0
    bounds=[0]+[i+1 for i,g in enumerate(gaps) if g>max(6.0, 8*med_gap)]
    for b in bounds:
        if b>=m-6: continue
        seg=cy[b+6:b+26]
        if len(seg)<5: continue
        base=med(seg)
        if cy[b] < base+0.17: continue
        window=cy[b:b+6]
        if min(window) > base+0.1: continue
        if window[0] != max(window): continue
        for j in range(b, min(b+6,m)):
            if cy[j] <= base+0.08 and j>b: break
            keep[j]=False
    return keep

def quantile(sorted_x, q):
    if not sorted_x: return 0.0
    pos=q*(len(sorted_x)-1); lo=int(pos); hi=min(lo+1,len(sorted_x)-1); f=pos-lo
    return sorted_x[lo]*(1-f)+sorted_x[hi]*f

def smooth_q(ct, cy, q=0.7, half=4):
    m=len(cy); s=[]
    for i in range(m):
        w=sorted(cy[max(0,i-half):min(m,i+half+1)])
        s.append(quantile(w,q))
    return s

def analyze2(ct, cy):
    m=len(cy)
    s=smooth_q(ct,cy)
    bs=max(1,m//120)
    bt=[]; by=[]; bidx=[]
    for i in range(0,m,bs):
        bt.append(med(ct[i:i+bs])); by.append(med(s[i:i+bs])); bidx.append(i)
    B=len(by)
    py=Prefix(by); py2=Prefix([x*x for x in by]); pt=Prefix(bt); pty=Prefix([a*b for a,b in zip(bt,by)]); pt2=Prefix([x*x for x in bt])
    def const_sse(i,j):
        cnt=j-i; ss=py.sum(i,j); return py2.sum(i,j)-ss*ss/cnt
    def line_sse(i,j):
        cnt=j-i
        if cnt<3: return const_sse(i,j)
        st=pt.sum(i,j); sy=py.sum(i,j); sty=pty.sum(i,j); st2=pt2.sum(i,j); sy2=py2.sum(i,j)
        den=cnt*st2-st*st
        if den<=1e-12: return const_sse(i,j)
        b=(cnt*sty-st*sy)/den; a=(sy-b*st)/cnt
        return max(sy2+cnt*a*a+b*b*st2-2*a*sy-2*b*sty+2*a*b*st,0.0)
    def line_params(i,j):
        cnt=j-i; st=pt.sum(i,j); sy=py.sum(i,j); sty=pty.sum(i,j); st2=pt2.sum(i,j)
        den=cnt*st2-st*st
        if den<=1e-12: return (sy/cnt,0.0)
        b=(cnt*sty-st*sy)/den; a=(sy-b*st)/cnt
        return a,b
    def span(bi0,bi1):
        start=bidx[bi0]; end=bidx[bi1] if bi1<B else m
        return end-start, (ct[end-1]-ct[start] if end>start else 0)
    sse0=const_sse(0,B)
    best_step=None
    for k in range(1,B):
        pc,ps=span(0,k); qc,qs=span(k,B)
        if pc<6 or ps<10 or qc<7 or qs<14: continue
        sse=const_sse(0,k)+const_sse(k,B)
        if best_step is None or sse<best_step[0]: best_step=(sse,k)
    best_rise=None
    for k in range(1,B-1):
        pc,ps=span(0,k); qc,qs=span(k,B)
        if pc<6 or ps<10 or qc<7 or qs<14: continue
        sse=const_sse(0,k)+line_sse(k,B)
        if best_rise is None or sse<best_rise[0]: best_rise=(sse,k)
    best_spike=None
    for k1 in range(1,B-1):
        pc,ps=span(0,k1)
        if pc<6 or ps<10: continue
        for k2 in range(k1+1,B):
            mc,ms=span(k1,k2); rc,rs=span(k2,B)
            if mc<4 or rc<4: continue
            if mc+rc<7 or (ct[-1]-ct[bidx[k1]])<14: continue
            sse=const_sse(0,k1)+const_sse(k1,k2)+const_sse(k2,B)
            if best_spike is None or sse<best_spike[0]: best_spike=(sse,k1,k2)
    return {"s":s,"bt":bt,"by":by,"bidx":bidx,"sse0":sse0,"step":best_step,"rise":best_rise,"spike":best_spike,"line_params":line_params}

def refine_split(ct, cy, approx, end=None):
    """Local const-const split refinement around reading index approx."""
    m=len(cy)
    lo_r=max(0, approx-15); hi_r=min(m, approx+12)
    if hi_r-lo_r<6: return None
    py=Prefix(cy); py2=Prefix([x*x for x in cy])
    def cs(i,j):
        cnt=j-i; ss=py.sum(i,j); return py2.sum(i,j)-ss*ss/cnt
    lo=max(lo_r+3, approx-8); hi=min(hi_r-3, approx+8)
    best=None
    for j in range(lo, hi+1):
        if j<=lo_r or j>=hi_r: continue
        sse=cs(lo_r,j)+cs(j,hi_r)
        if best is None or sse<best[0]: best=(sse,j)
    if best is None: return None
    j=best[1]
    return (ct[j-1]+ct[j])/2 if 0<j<len(ct) else ct[0]

def rise_onset(ct, s, pre_end_idx, end_level):
    npre=max(6, int(pre_end_idx*0.6))
    L0=med(s[:npre])
    total=end_level-L0
    if total<=0.1: return None
    off=max(0.07, 0.09*total)
    thr=L0+off
    persist=L0+max(0.05,0.07*total)
    m=len(s); ta=None
    for i in range(2,m):
        if s[i]>=thr and all(x>=persist for x in s[i:i+12]):
            ta=i; break
    if ta is None: return None
    onset=(ct[ta-1]+ct[ta])/2
    j=min(ta+8, m-1)
    gap_near = any(ct[x+1]-ct[x]>2.5 for x in range(max(0,ta-1), j))
    if j>ta and ct[j]>ct[ta] and not gap_near:
        slope=(s[j]-s[ta])/(ct[j]-ct[ta])
        if slope>1e-6:
            delay=off/slope
            if delay>5:
                onset-=min(12.0, delay-4)
    return max(ct[0], onset)

def rise_onset2(ct, cy, r0):
    """Model-based rise onset on the smoothed log series: windowed const+line
    split search, then a line/pre-level intersection to undo the split bias."""
    m=len(cy)
    if r0<=0 or r0>=m: return None
    lo=max(0, r0-18); hi=min(m, r0+max(24,(m-r0)//2))
    if hi-lo<10: return None
    ts=ct[lo:hi]; ys=cy[lo:hi]; n=len(ts)
    py=[0.0]; py2=[0.0]; pt=[0.0]; pty=[0.0]; pt2=[0.0]
    for x,y in zip(ts,ys):
        py.append(py[-1]+y); py2.append(py2[-1]+y*y); pt.append(pt[-1]+x); pty.append(pty[-1]+x*y); pt2.append(pt2[-1]+x*x)
    def cs(i,j):
        cnt=j-i; ss=py[j]-py[i]; return (py2[j]-py2[i])-ss*ss/cnt
    def ls(i,j):
        cnt=j-i
        if cnt<3: return cs(i,j)
        st=pt[j]-pt[i]; sy=py[j]-py[i]; sty=pty[j]-pty[i]; st2=pt2[j]-pt2[i]; sy2=py2[j]-py2[i]
        den=cnt*st2-st*st
        if den<=1e-12: return cs(i,j)
        b=(cnt*sty-st*sy)/den; a=(sy-b*st)/cnt
        return max(sy2+cnt*a*a+b*b*st2-2*a*sy-2*b*sty+2*a*b*st,0.0)
    best=None
    for j in range(3, n-3):
        sse=cs(0,j)+ls(j,n)
        if best is None or sse<best[0]: best=(sse,j)
    if best is None: return None
    jl=best[1]; j=lo+jl
    if j<=0: return ct[0]
    if j>=m: return ct[-1]
    return (ct[j-1]+ct[j])/2

def rise_onset4(ct, s, r0):
    """MLE onset under a flexible rise shape: const before tau, quadratic
    after tau, fitted on the smoothed series. Localises accelerating rises
    whose early slope is too shallow for threshold/split methods."""
    m=len(s)
    if r0<=0 or r0>=m: return None
    w0=max(0, r0-40)
    tref=ct[w0]; scale=50.0
    P=[[0.0] for _ in range(9)]
    for i in range(w0, m):
        u=(ct[i]-tref)/scale; y=s[i]
        vals=(1.0, u, u*u, u*u*u, u*u*u*u, y, u*y, u*u*y, y*y)
        for k in range(9): P[k].append(P[k][-1]+vals[k])
    def seg(k, i, j): return P[k][j-w0]-P[k][i-w0]
    def const_sse(i, j):
        cnt=seg(0,i,j); sy=seg(5,i,j); sy2=seg(8,i,j)
        return sy2-sy*sy/cnt if cnt>0 else 0.0
    def quad_sse(i, j):
        cnt=seg(0,i,j)
        if cnt<5: return const_sse(i,j)
        S=[seg(k,i,j) for k in range(9)]
        A=[[S[0],S[1],S[2]],[S[1],S[2],S[3]],[S[2],S[3],S[4]]]
        rhs=[S[5],S[6],S[7]]
        M=[row[:]+[rhs[k]] for k,row in enumerate(A)]
        for c in range(3):
            p=max(range(c,3), key=lambda r: abs(M[r][c]))
            if abs(M[p][c])<1e-12: return const_sse(i,j)
            M[c],M[p]=M[p],M[c]
            for r in range(3):
                if r!=c:
                    f=M[r][c]/M[c][c]
                    for cc in range(c,4): M[r][cc]-=f*M[c][cc]
        coef=[M[k][3]/M[k][k] for k in range(3)]
        return max(S[8]-(coef[0]*S[5]+coef[1]*S[6]+coef[2]*S[7]),0.0)
    lo_t=max(w0+3, r0-25); hi_t=min(m-8, r0+max(10,(m-r0)//3))
    if hi_t<=lo_t: return None
    best=None
    for tau in range(lo_t, hi_t+1):
        sse=const_sse(w0,tau)+quad_sse(tau,m)
        if best is None or sse<best[0]: best=(sse,tau)
    tau=best[1]
    return (ct[tau-1]+ct[tau])/2 if 0<tau<m else ct[0]

def _quad_share(ct, ys, tau):
    """Share of the fitted rise due to the quadratic term, fitting
    y ~ a + b*u + c*u^2 (u in [0,1]) on [tau, end): high for accelerating
    rises, ~0 or negative for linear/decelerating ones."""
    m=len(ys)
    if tau<0 or m-tau<6: return 0.0
    t0=ct[tau]; D=ct[-1]-t0
    if D<=0: return 0.0
    S=[0.0]*5; Q=[0.0]*3
    for k in range(tau, m):
        u=(ct[k]-t0)/D; y=ys[k]; p=1.0
        for e in range(5): S[e]+=p; p*=u
        p=1.0
        for e in range(3): Q[e]+=p*y; p*=u
    A=[[S[a+b] for b in range(3)] for a in range(3)]
    M=[row[:]+[Q[k]] for k,row in enumerate(A)]
    for c in range(3):
        piv=max(range(c,3), key=lambda r: abs(M[r][c]))
        if abs(M[piv][c])<1e-12: return 0.0
        M[c],M[piv]=M[piv],M[c]
        for r in range(3):
            if r!=c:
                f=M[r][c]/M[c][c]
                for cc in range(c,4): M[r][cc]-=f*M[c][cc]
    a,b,c=[M[k][3]/M[k][k] for k in range(3)]
    rise_fit=b+c
    if rise_fit<=0.05: return 0.0
    return c/rise_fit

def rise_onset_best(ct, s, cy, r0):
    """Choose between the split+intersection onset (o3) and the quadratic-MLE
    onset (o4): o4 only on dense, low-noise series whose rise is genuinely
    convex (a large quadratic share of the fitted rise); o3 otherwise."""
    o3=rise_onset3(ct, s, cy, r0)
    m=len(cy)
    if m<8: return o3
    gaps=[ct[i+1]-ct[i] for i in range(m-1)]
    med_gap=med([g for g in gaps if g>0]) if gaps else 1.0
    diffs=[abs(cy[i+1]-cy[i]) for i in range(m-1)]
    sig=med(diffs)/0.954 if diffs else 0.0
    if med_gap>2.5 or sig>0.046: return o3
    o4=rise_onset4(ct, s, r0)
    if o4 is None: return o3
    if o3 is None: return o4
    def tidx(x):
        for i,tt in enumerate(ct):
            if tt>=x: return i
        return m-1
    if _quad_share(ct, s, tidx(o4))>=0.25: return o4
    return o3

def rise_onset3(ct, s, cy, r0):
    """Split on the smoothed series (stable), then intersect a line fitted on
    the RAW log series with the raw pre-level (the q70 smoother biases the
    kink late; the raw fit does not)."""
    split_t=rise_onset2(ct, s, r0)
    if split_t is None: return None
    m=len(cy)
    lo=max(0, r0-18); hi=min(m, r0+max(24,(m-r0)//2))
    # reading index of the split point within the window
    j=None
    for i in range(lo, hi):
        if ct[i]>=split_t: j=i; break
    if j is None: j=hi-1
    if hi-j<4 or j-lo<1: return split_t
    ts=ct[j:hi]; ys=cy[j:hi]; n=len(ts)
    st=sum(ts); sy=sum(ys); sty=sum(a*b for a,b in zip(ts,ys)); st2=sum(a*a for a in ts)
    den=n*st2-st*st
    if den<=1e-12: return split_t
    b=(n*sty-st*sy)/den; a=(sy-b*st)/n
    if b<=1e-5: return split_t
    pre=cy[lo:j] if j-lo>=3 else cy[:max(3, r0)]
    if len(pre)<2: return split_t
    L0=med(pre)
    x=(L0-a)/b
    if split_t-20 <= x <= split_t+20 and ct[0]-1 <= x <= ct[-1]:
        return x
    return split_t

def tail_check(ct, cv, cy, at=None):
    m=len(ct)
    if m<17: return None,None
    base=med(cy[:-8])
    # robust noise scale of the pre-tail series (successive diffs + MAD)
    pre=cy[:-8]
    diffs=[abs(pre[i+1]-pre[i]) for i in range(len(pre)-1)]
    sig_d=med(diffs)/0.954 if diffs else 0.0
    sig_m=1.4826*med([abs(x-base) for x in pre]) if pre else 0.0
    sig=max(sig_d, 0.7*sig_m)
    thr=base+max(0.09, 1.9*sig)
    elev_idx=[]
    for i in range(m-1, max(-1,m-11), -1):
        if cy[i]>thr: elev_idx.append(i)
    if not elev_idx: return None,None
    first_elev=min(elev_idx); cnt=len(elev_idx)
    if cnt<2 or cnt>5: return None,None
    if first_elev < m-7: return None,None
    if cy[-1] <= base+0.05: return None,None
    if med([cy[i] for i in elev_idx])-base < max(0.13, 2.6*sig): return None,None
    frac_earlier=sum(1 for i in range(first_elev) if cy[i]>thr)/max(1,first_elev)
    if frac_earlier>0.15: return None,None
    run=0; blocked=False
    for i in range(first_elev):
        run=run+1 if cy[i]>thr else 0
        if run>=4: blocked=True; break
    if blocked: return None,None
    # guard: the level just before the tail must not already be elevated (a confirmed change's end pile)
    prev=cy[max(0,first_elev-20):first_elev]
    if prev:
        frac_prev=sum(1 for x in prev if x>base+0.05)/len(prev)
        if frac_prev>0.35: return None,None
        if med(prev[-8:])>base+0.06: return None,None
    # SPEC: both time calculations use the full active timestamps (glitches kept)
    if at:
        fe_t=ct[first_elev]
        pre_dep=[tt for tt in at if tt<fe_t]
        last_pre=pre_dep[-1] if pre_dep else fe_t
        mid=(last_pre+fe_t)/2
        if at[-1]-mid < 7:
            return "insufficient_data", None
        return None,None
    mid=(ct[first_elev-1]+ct[first_elev])/2 if first_elev>0 else ct[0]
    if ct[-1]-mid < 7:
        return "insufficient_data", None
    return None,None

def solve(t, v):
    # sanitize: keep only finite, positive readings at strictly increasing finite times
    clean_t=[]; clean_v=[]; last_t=None
    for tt, vv in zip(t, v):
        if isinstance(tt,(int,float)) and isinstance(vv,(int,float)) and math.isfinite(tt) and math.isfinite(vv) and vv>0 and (last_t is None or tt>last_t):
            clean_t.append(float(tt)); clean_v.append(float(vv)); last_t=tt
    t, v = clean_t, clean_v
    if len(t)<4:
        return {"label":"insufficient_data","onset_time":None}
    active=detect_floor(t,v)
    at=[tt for tt,a in zip(t,active) if a]; av=[vv for vv,a in zip(v,active) if a]
    if len(at)<15 or (at and at[-1]-at[0]<14):
        return {"label":"insufficient_data","onset_time":None}
    gk=remove_glitches(at,av)
    ct0=[tt for tt,k in zip(at,gk) if k]; cv0=[vv for vv,k in zip(av,gk) if k]
    cy0=[math.log10(x) for x in cv0]
    tk=remove_transients(ct0,cy0)
    ct=[tt for tt,k in zip(ct0,tk) if k]; cv=[vv for vv,k in zip(cv0,tk) if k]
    cy=[math.log10(x) for x in cv]
    if len(ct)>9000:
        # decimate the middle, keep the first and last 50 readings intact
        f=(len(ct)-100)//6000+1
        ct=ct[:50]+ct[50:-50:f]+ct[-50:]; cv=cv[:50]+cv[50:-50:f]+cv[-50:]; cy=cy[:50]+cy[50:-50:f]+cy[-50:]
    A=analyze2(ct,cy)
    s=A["s"]; bt=A["bt"]; by=A["by"]; bidx=A["bidx"]; B=len(by)
    def block_med(i,j): return med(by[i:j])
    def med_abs_diff(arr):
        if len(arr)<2: return 0.0
        return med([abs(arr[i+1]-arr[i]) for i in range(len(arr)-1)])
    use_raw = med_abs_diff(cy) <= max(0.12, 2.5*med_abs_diff(s))
    refine_series = cy if use_raw else s
    def onset_from_block(k, end=None):
        ri=bidx[k]
        if end is None: end=min(len(ct), ri+12)
        r=refine_split(ct,refine_series,ri,end=end)
        if r is not None: return r
        return ct[0] if ri<=0 else (ct[ri-1]+ct[ri])/2
    label=None; onset=None
    sp=A["spike"]; st=A["step"]; ri=A["rise"]
    if sp:
        sse,k1,k2=sp
        m0=block_med(0,k1); m1=block_med(k1,k2); m2=block_med(k2,B)
        elev=m1-m0
        if elev>=0.14 and (m1-m2)>=0.62*elev and abs(m2-m0)<=0.38*elev and sse<=A["sse0"]*0.85:
            label="spike_recovery"
            onset=onset_from_block(k1)
    if label is None and st:
        sse,k=st; pre_med=block_med(0,k); delta=block_med(k,B)-pre_med
        if delta>=0.065 and sse<=A["sse0"]*0.92:
            t_start=bt[k]; t_end=bt[-1]; dur=t_end-t_start
            ri0=bidx[k]
            pre_raw=med(cy[:ri0]) if ri0>=3 else pre_med
            early_r=[cy[i] for i in range(ri0,len(cy)) if ct[i]<=t_start+dur/3]
            late_r=[cy[i] for i in range(ri0,len(cy)) if ct[i]>=t_start+2*dur/3]
            e_early=med(early_r) if early_r else block_med(k,B)
            e_late=med(late_r) if late_r else e_early
            elevation=e_early-pre_raw
            pre_med_r=pre_raw
            if elevation>=0.12 and (e_early-e_late)>=max(0.06,0.35*elevation) and (e_late-pre_med_r)<=0.7*elevation:
                label="spike_recovery"; onset=onset_from_block(k)
            else:
                post=by[k:]; half=k+len(post)//2
                e2=block_med(k,half) if half>k else block_med(k,B)
                e3=block_med(half,B) if half<B else e2
                is_rise=False; rise_k=None
                if ri:
                    a,b=A["line_params"](ri[1],B)
                    tot=b*(bt[-1]-bt[ri[1]]) if b>0 else 0.0
                    if tot>=0.15 and ri[0]<=sse*0.92: is_rise=True; rise_k=ri[1]
                if e3-e2>=max(0.08,0.35*delta):
                    # the rise must already show by the third quarter of the
                    # post segment, not only in a final-quarter tail bump
                    segB=by[k:]
                    if len(segB)>=8:
                        q=len(segB)//4
                        q1=med(segB[:q]); q3=med(segB[2*q:3*q])
                        if q3-q1>=0.35*(e3-e2): is_rise=True
                    else:
                        is_rise=True
                if k>=8:
                    pb=[0.0]; pb2=[0.0]
                    for x in by[:k]:
                        pb.append(pb[-1]+x); pb2.append(pb2[-1]+x*x)
                    def cs(i,j):
                        cnt=j-i; ss=pb[j]-pb[i]; return pb2[j]-pb2[i]-ss*ss/cnt
                    sse_pre=cs(0,k); best=None
                    for kk in range(3,k-2):
                        i0=bidx[0]; i1=bidx[kk]; i2=bidx[k]
                        c1=i1-i0; s1=ct[i1-1]-ct[i0] if c1>0 else 0
                        c2=i2-i1; s2=ct[i2-1]-ct[i1] if c2>0 else 0
                        if c1<6 or s1<10 or c2<6 or s2<5: continue
                        d2=block_med(kk,k)-block_med(0,kk)
                        if d2 < max(0.12, 0.6*delta): continue
                        if cs(0,kk)+cs(kk,k) > sse_pre*0.7: continue
                        if best is None or d2>best[1]: best=(kk,d2)
                    if best is not None:
                        is_rise=True
                        label="sustained_rise"
                        end_level=med(s[-max(5,len(s)//5):])
                        onset=onset_from_block(best[0])
                        if onset is None: onset=rise_onset_best(ct,s,cy,bidx[best[0]])
                        if onset is None: onset=rise_onset(ct,s,bidx[best[0]],end_level)
                if label is None:
                    if is_rise:
                        label="sustained_rise"
                        end_level=med(s[-max(5,len(s)//5):])
                        r0=bidx[rise_k] if rise_k is not None else bidx[k]
                        onset=rise_onset_best(ct,s,cy,r0)
                        if onset is None: onset=rise_onset(ct,s,bidx[k],end_level)
                        if onset is None: onset=onset_from_block(k)
                    else:
                        label="step_stable"; onset=onset_from_block(k)
    if label in ("step_stable","sustained_rise","spike_recovery") and onset is not None:
        # spec confirmation counts ACTIVE readings (glitches included):
        # >=6 strictly before onset spanning >=10d, >=7 at/after onset spanning >=14d
        # (1.5d tolerance absorbs onset-estimate error at the boundary)
        pre=[tt for tt in at if tt<onset+1.5]; post=[tt for tt in at if tt>=onset-1.5]
        pre_n=len(pre); post_n=len(post)
        pre_span=(pre[-1]-pre[0]) if pre_n>=2 else 0
        post_span=(post[-1]-post[0]) if post_n>=2 else 0
        if pre_n<6 or pre_span<10 or post_n<7 or post_span<14:
            label=None; onset=None
    if label in ("step_stable","sustained_rise","spike_recovery") and onset is not None:
        # Rule C precedence: if the tail pattern is a Rule C departure and the
        # change found is carried by those few tail readings alone, the SPEC
        # classifies it as insufficient_data, not as a confirmed change
        lab2,_=tail_check(ct,cv,cy,at)
        if lab2=="insufficient_data":
            pre_vals=[cy[i] for i in range(len(cy)) if ct[i]<onset]
            if pre_vals:
                pl=med(pre_vals)
                elev_after=sum(1 for i in range(len(cy)) if ct[i]>=onset and cy[i]>pl+0.09)
                if elev_after<=5:
                    label="insufficient_data"; onset=None
    if label is None:
        label2,onset2=tail_check(ct,cv,cy,at)
        if label2: label=label2; onset=None
    if label is None:
        label="no_change"; onset=None
    return {"label":label,"onset_time":onset}


def main():
    import os
    indir=os.environ.get("MAKEFUN_INPUT_DIR","/input")
    outdir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
    os.makedirs(outdir, exist_ok=True)
    try:
        names=sorted(os.listdir(indir))
    except OSError:
        names=[]
    for name in names:
        if not name.endswith(".in"):
            continue
        stem=name[:-3]
        try:
            with open(os.path.join(indir,name),"r",encoding="utf-8") as fh:
                data=json.loads(fh.read())
            result=solve(data["timestamps"], data["values"])
        except Exception:
            result={"label":"no_change","onset_time":None}
        with open(os.path.join(outdir,stem+".out"),"w",encoding="utf-8") as fh:
            fh.write(json.dumps(result)+"\n")

if __name__=="__main__":
    main()
