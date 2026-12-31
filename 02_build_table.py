"""Builds olives_eye_visit_table.csv (table-building half of the December script; the baselines are now in 03)."""
import sys, numpy as np, pandas as pd
o=sys.argv[1]
T=pd.read_csv(f"{o}/trex_visits_debug.csv"); P=pd.read_csv(f"{o}/prime_visits_debug.csv")
T['week_source']=np.where(T.week.notna(),'vision sheet',np.where(T.arm=='Monthly','assumed 4-weekly',''))
T['week']=T.week.fillna(T.week_assumed)
T['visit_num']=T.vn
P['week_source']='folder name'; P=P.sort_values(['Eye_ID','week']); P['visit_num']=P.groupby('Eye_ID').cumcount()+1
cols=['trial','arm','sid','Patient_ID','Eye_ID','eye','visit_num','week','week_source','CST','BCVA','n_bscans']
D=pd.concat([T[cols],P[cols]]).sort_values(['trial','Eye_ID','visit_num']).reset_index(drop=True)
g=D.groupby(['trial','Eye_ID'])
for c in ['CST','BCVA','week']:
    D[f'next_{c}']=g[c].shift(-1); D[f'prev_{c}']=g[c].shift(1)
D['weeks_to_next']=D.next_week-D.week; D['weeks_since_prev']=D.week-D.prev_week
D['CST_change_prev']=D.CST-D.prev_CST; D['BCVA_change_prev']=D.BCVA-D.prev_BCVA
base=g.CST.transform('first'); D['CST_baseline']=base; D['BCVA_baseline']=g.BCVA.transform('first')
D['weeks_from_baseline']=D.week-g.week.transform('first')
pats=D.Patient_ID.unique(); rng=np.random.RandomState(42); rng.shuffle(pats)
fold={p:i%5 for i,p in enumerate(pats)}; D['fold']=D.Patient_ID.map(fold)
D.to_csv("olives_eye_visit_table.csv",index=False)
print("rows:",len(D)," eyes:",D.groupby('trial').Eye_ID.nunique().to_dict()," patients:",D.Patient_ID.nunique())
print("week source:",D.week_source.value_counts(dropna=False).to_dict())
