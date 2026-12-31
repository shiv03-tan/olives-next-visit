import sys, re, numpy as np, pandas as pd
b=sys.argv[1]; out=sys.argv[2]
F=f"{b}/full_labels/OCT-DME.xlsx"
d=pd.read_excel(f"{b}/full_labels/Clinical_Data_Images.xlsx")
# ---- image-level visits
def vis(df):
    return df.groupby(['trial','arm','sid','visit','eye']).agg(Patient_ID=('Patient_ID','first'),Eye_ID=('Eye_ID','first'),CST=('CST','first'),BCVA=('BCVA','first'),n_bscans=('File_Path','size')).reset_index()
p=d.File_Path.str.strip('/').str.split('/',expand=True)
tr=d[p[0]=='TREX DME'].copy(); q=p[p[0]=='TREX DME']
tr['trial'],tr['arm'],tr['sid'],tr['visit'],tr['eye']='TREX-DME',q[1],q[2],q[3],q[4]
pr=d[p[0]=='Prime_FULL'].copy(); q=p[p[0]=='Prime_FULL']
pr['trial'],pr['arm'],pr['sid'],pr['visit'],pr['eye']='PRIME','',q[1],q[2],q[3]
T=vis(tr); P=vis(pr)
T['vn']=T.visit.str[1:].astype(int); P['week']=P.visit.str[1:].astype(float)
# ---- clinical sheets: per study ID, visit k -> ETDRS, OCT
def sheet_visits(name):
    x=pd.read_excel(F,sheet_name=name,header=None)
    hdr=x.iloc[3].astype(str).str.strip().tolist(); vnum=x.iloc[2].tolist()
    rows=[]
    # find ETDRS / OCT columns and assign visit number from nearest preceding vnum
    cur=None; cols={}
    for j,h in enumerate(hdr):
        if pd.notna(vnum[j]) and str(vnum[j]).strip().isdigit(): cur=int(vnum[j])
        if j==1 and h.startswith('Screen'): cur=1
        if cur is None: continue
        if h=='ETDRS': cols.setdefault(cur,{})['e']=j
        if h=='OCT': cols.setdefault(cur,{})['o']=j
    for i in range(4,len(x)):
        sid=x.iat[i,0]
        if not isinstance(sid,str) or not re.match(r'^\d{4}[A-Z]O[DS]$',sid.strip()): continue
        for k,c in cols.items():
            e=pd.to_numeric(x.iat[i,c.get('e',0)],errors='coerce') if 'e' in c else np.nan
            o=pd.to_numeric(x.iat[i,c.get('o',0)],errors='coerce') if 'o' in c else np.nan
            rows.append((sid.strip(),k,e,o))
    return pd.DataFrame(rows,columns=['sid','vn','ETDRS_s','OCT_s'])
S=pd.concat([sheet_visits(s) for s in ['TREX','GILA','Monthly']])
m=T.merge(S,on=['sid','vn'],how='left')
print("image visits matched to sheet:",m.OCT_s.notna().sum(),"/",len(m),
      " CST equal:",(m.CST==m.OCT_s).sum()," BCVA equal:",(m.BCVA==m.ETDRS_s).sum())
# ---- vision sheets: rows of (week, ETDRS) without IDs; align by ETDRS sequence
def vision(name):
    v=pd.read_excel(F,sheet_name=name,header=None).iloc[1:]
    seqs=[]
    for _,r in v.iterrows():
        vals=r.tolist(); pairs=[]
        for j in range(0,len(vals)-1,2):
            w=0.0 if j==0 else pd.to_numeric(vals[j],errors='coerce'); e=pd.to_numeric(vals[j+1],errors='coerce')
            if pd.notna(e): pairs.append((w,e))
        seqs.append(pairs)
    return seqs
week={}
for arm,vs in [('TREX','TREX Vision'),('GILA','GILA Vision')]:
    seqs=vision(vs)
    sub=S[S.sid.str[4]==arm[0]].sort_values(['sid','vn'])
    ok=0
    for sid,g in sub.groupby('sid'):
        es=g.dropna(subset=['ETDRS_s'])
        tgt=list(es.ETDRS_s)
        best=None
        for s in seqs:
            se=[e for _,e in s]
            if len(se)>=4 and se[:6]==tgt[:6] and len(se)==len(tgt): best=s;break
        if best is None: continue
        ok+=1
        for (k,(w,_)) in zip(es.vn,best): week[(sid,k)]=w
    print(arm,"eyes aligned to vision weeks:",ok,"/",sub.sid.nunique())
m['week']=[week.get((s,k),np.nan) for s,k in zip(m.sid,m.vn)]
m.loc[m.arm=='Monthly','week_assumed']=(m.vn-1)*4.0
print("TREX visits with week from sheets:",m.week.notna().sum(),"/",len(m))
print(m.groupby('arm').week.apply(lambda s:s.notna().mean()).round(2).to_dict())
m.to_csv(f"{out}/trex_visits_debug.csv",index=False); P.to_csv(f"{out}/prime_visits_debug.csv",index=False)
