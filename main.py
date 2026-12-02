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
    if sum(low[-8:])>=7 and any(not l for l in low[:-8]): return [True]*len(v)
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

def tail_check(ct, cv, cy):
    m=len(ct)
    if m<17: return None,None
    base=med(cy[:-8])
    thr=base+0.09
    elev_idx=[]
    for i in range(m-1, max(-1,m-11), -1):
        if cy[i]>thr: elev_idx.append(i)
    if not elev_idx: return None,None
    first_elev=min(elev_idx); cnt=len(elev_idx)
    if cnt<2 or cnt>5: return None,None
    if first_elev < m-7: return None,None
    if cy[-1] <= base+0.05: return None,None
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
                is_rise=False
                if ri and ri[0]<=sse*0.8:
                    a,b=A["line_params"](ri[1],B)
                    if b>0 and b*(bt[-1]-bt[ri[1]])>=0.18: is_rise=True
                if e3-e2>=max(0.08,0.35*delta): is_rise=True
                if not is_rise and k>=8:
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
                        onset=rise_onset(ct,s,bidx[best[0]],end_level)
                        if onset is None: onset=onset_from_block(best[0])
                if label is None:
                    if is_rise:
                        label="sustained_rise"
                        end_level=med(s[-max(5,len(s)//5):])
                        onset=rise_onset(ct,s,bidx[k],end_level)
                        if onset is None: onset=onset_from_block(k)
                    else:
                        label="step_stable"; onset=onset_from_block(k)
    if label in ("step_stable","sustained_rise","spike_recovery") and onset is not None:
        # spec confirmation: >=6 pre readings spanning >=10d, >=7 post readings spanning >=14d (active, cleaned)
        ri_on=None
        for i,tt in enumerate(ct):
            if tt>=onset: ri_on=i; break
        if ri_on is not None:
            pre_n=ri_on; post_n=len(ct)-ri_on
            pre_span=(ct[ri_on-1]-ct[0]) if ri_on>=1 else 0
            post_span=(ct[-1]-ct[ri_on]) if post_n>=1 else 0
            if pre_n<6 or pre_span<10 or post_n<7 or post_span<14:
                label=None; onset=None
    if label is None:
        label2,onset2=tail_check(ct,cv,cy)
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
