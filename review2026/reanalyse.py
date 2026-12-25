"""Revision 1.1: matched severity and selected functional assay sensitivity.
Run in original v1.0.0 repository root with this folder as review2026/.
Inputs are frozen previous analysis outputs; source-row audit optional.
"""
from pathlib import Path
import numpy as np,pandas as pd,json,re
from scipy.stats import spearmanr,rankdata
from sklearn.metrics import roc_auc_score
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent.parent; P=Path(__file__).resolve().parent;O=P/'results';F=P/'figures';O.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
rng=np.random.default_rng(20261222)
d=pd.read_csv(R/'peer_revision/results/matched_benchmark_variants.csv')
v=pd.read_csv(R/'closure/results/cdc_variant_severity.csv')
a=pd.read_csv(R/'peer_revision/results/paired_predictor_benchmark.csv')
m=pd.read_csv(R/'closure/results/cdc_mapping_flow.csv')
scores=['AlphaMissense','REVEL','BLOSUM_damage','pLDDT']
flow=[];within=[];coverage=[];threshold=[]
for g in ['F8','F9']:
 h=v[v.gene==g];j=d[(d.dataset=='CDC')&(d.gene==g)];k=m[m.gene==g].iloc[0];q=j[~j.mild_flag.astype(bool)]
 r=dict(gene=g,source_rows=int(k.source_rows),nonmissense_rows=int(k.source_rows-k.missense_type_rows),missense=int(k.missense_type_rows),noncanonical=int(k.missense_type_rows-k.canonical_snv),canonical=int(k.canonical_snv),protein_discordance=int(k.protein_name_disagreement),matched_rows=int(k.matched),collapsed_rows=int(k.matched-len(h)),unique=len(h),missing_flags=int((h.n_flags==0).sum()),multiple_flags=int((h.n_flags>1).sum()),single=len(j),mild_only=int(j.mild_flag.sum()),primary_before=len(q),primary_complete=len(q.dropna(subset=scores)),broad_complete=len(j.dropna(subset=scores)))
 assert r['missing_flags']+r['multiple_flags']+r['single']==r['unique']
 for endpoint,b in [('severe_vs_moderate',q),('severe_vs_other',j)]:
  complete=b.dropna(subset=scores)
  for sc in scores:
   coverage.append(dict(gene=g,endpoint=endpoint,score=sc,eligible=len(b),missing=int(b[sc].isna().sum()),complete=len(complete),discordant_REVEL=int(b.revel_score_disagreement.eq(True).sum()) if sc=='REVEL' else 0))
  for sc in scores:
   t=[];n=0
   for pos,z in complete.groupby('pos'):
    u=z.loc[z.label==1,sc].to_numpy();v0=z.loc[z.label==0,sc].to_numpy()
    if len(u) and len(v0):
     delta=u[:,None]-v0[None,:];t.append(np.mean((delta>0)+.5*(delta==0)));n+=delta.size
   t=np.array(t);draw=rng.choice(t,(6000,len(t)),replace=True).mean(axis=1)
   within.append(dict(gene=g,endpoint=endpoint,score=sc,mixed_residues=len(t),opposite_label_pairs=n,mean_residue_AUC=t.mean(),lcl=np.quantile(draw,.025),ucl=np.quantile(draw,.975)))
  for sc,cut in [('AlphaMissense',.34),('AlphaMissense',.5),('AlphaMissense',.564),('REVEL',.5),('REVEL',.75)]:
   y=complete.label.to_numpy();p=complete[sc].to_numpy()>=cut;threshold.append(dict(gene=g,endpoint=endpoint,score=sc,cutoff=cut,n=len(y),positive=int(y.sum()),negative=int((y==0).sum()),sensitivity=p[y==1].mean(),specificity=(~p[y==0]).mean()))
 flow.append(r)
for name,rows in [('eligibility',flow),('predictor_coverage',coverage),('within_position',within),('threshold_complete_case',threshold)]:
 pd.DataFrame(rows).to_csv(O/(name+'.csv'),index=False)
# Recalculate assay intervals on residue clusters and explicitly ordinal ND observations.
f=pd.read_csv(R/'extension/results/fviii_external_assay.csv')
# Assign a rank only: ND ties are worse than all quantified observations; no numerical activity imputation.
f['damage_order']=rankdata(np.where(f.status.eq('not_detected'),np.inf,-f.activity_pct_WT))
fix=pd.read_csv(R/'remaining/results/fix_activity_mapped.csv')
for file,table,field in [(R/'extension/inputs/F8.json',f,'mutation'),(R/'remaining/inputs/canonical/F9.json',fix,'protein_variant')]:
 seq=json.loads(file.read_text())['sequence']
 for m in table[field]:
  assert re.fullmatch(r'[A-Z][0-9]+[A-Z]',m) and seq[int(m[1:-1])-1]==m[0] and m[0]!=m[-1],(file,m)
stats=[]
def corr(a,b):
 
 if len(np.unique(a))<2 or len(np.unique(b))<2:return np.nan
 a=rankdata(a);b=rankdata(b);a-=a.mean();b-=b.mean();return np.dot(a,b)/np.sqrt(np.dot(a,a)*np.dot(b,b))
def assay(t,position,targets,cols,subset):
 groups=[np.flatnonzero(t[position].to_numpy()==i) for i in t[position].unique()]
 ii=[np.concatenate([groups[k] for k in rng.integers(0,len(groups),len(groups))]) for _ in range(6000)]
 for sc,sign in cols:
  y=t[targets].to_numpy();s=sign*t[sc].to_numpy();bs=np.array([corr(y[i],s[i]) for i in ii]);valid=bs[np.isfinite(bs)]
  stats.append(dict(subset=subset,n=len(t),residues=len(groups),score=sc,direction=sign,rho=corr(y,s),lcl=np.quantile(valid,.025),ucl=np.quantile(valid,.975),valid_bootstraps=len(valid)))
q=f[f.status.eq('quantified')].copy();q['negative_activity']=-q.activity_pct_WT
assay(q,'position','negative_activity',[('am_pathogenicity',1),('plddt',1)],'FVIII quantified')
assay(f,'position','damage_order',[('am_pathogenicity',1),('plddt',1)],'FVIII ordered including ND')
assay(fix,'pos','damage_rank',[('am_pathogenicity',1),('plddt',1),('secretion_score',-1)],'FIX ordinal')
pd.DataFrame(stats).to_csv(O/'activity_uncertainty.csv',index=False)
loo=[]
for i,row in fix.iterrows():
 t=fix.drop(i)
 for sc,sign in [('am_pathogenicity',1),('plddt',1),('secretion_score',-1)]:
  loo.append(dict(omitted=row.protein_variant,score=sc,rho=corr(t.damage_rank,sign*t[sc])))
pd.DataFrame(loo).to_csv(O/'fix_leave_one_out.csv',index=False)
f.to_csv(O/'fviii_selected_assay.csv',index=False);fix.to_csv(O/'fix_selected_assay.csv',index=False)
# Figure 1: exact eligibility counts, two aligned columns.
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,2,figsize=(8.4,7.2))
for ax,r in zip(axs,flow):
 ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1);ax.set_title(r['gene']+' ('+('CHAMP' if r['gene']=='F8' else 'CHBMP')+' 2022)',fontweight='bold')
 cells=[(f"Source records: {r['source_rows']:,}",f"Exclude {r['nonmissense_rows']:,} non-missense"),(f"Missense records: {r['missense']:,}",f"Exclude {r['noncanonical']} noncanonical coding SNVs"),(f"Canonical coding SNVs: {r['canonical']:,}",f"Exclude {r['protein_discordance']} protein-name disagreements"),(f"Reference-mapped rows: {r['matched_rows']:,}",f"Collapse {r['collapsed_rows']} excess nucleotide rows"),(f"Unique substitutions: {r['unique']:,}",f"Exclude {r['missing_flags']} missing; {r['multiple_flags']} conflicting"),(f"Single category: {r['single']:,}",f"Exclude {r['mild_only']} mild-only for primary"),(f"Severe/moderate eligible: {r['primary_before']:,}",f"Exclude {r['primary_before']-r['primary_complete']} REVEL missing/disagreeing"),(f"Primary matched: {r['primary_complete']:,}",f"Broad sensitivity: {r['broad_complete']:,} matched")]
 for ix,(lab,note) in enumerate(cells):
  y=.94-ix*.12
  ax.text(.5,y,lab,ha='center',va='center',fontsize=10.2,bbox=dict(boxstyle='round,pad=.42',fc='#e9f0f4' if ix!=7 else '#c9dbe3',ec='#45606d',lw=.8))
  ax.text(.5,y-.047,note,ha='center',va='center',fontsize=8.3,color='#3c484e')
  if ix<7:ax.annotate('',(.5,y-.09),(.5,y-.067),arrowprops={'arrowstyle':'->','color':'#53666e','lw':.8})
fig.tight_layout();fig.savefig(F/'Figure_1_Eligibility.png',dpi=250,bbox_inches='tight');fig.savefig(F/'Figure_1_Eligibility.pdf',bbox_inches='tight');plt.close(fig)
# Figure 2: endpoint-specific panels and score directions; no apparent within-sample contrasts.
fig,axs=plt.subplots(3,1,figsize=(6.8,8.5),sharex=True)
colors=['#1d5a72','#a86436','#767676','#414141'];names={'AlphaMissense':'AlphaMissense ↑','REVEL':'REVEL ↑','BLOSUM_damage':'−BLOSUM62 ↑','pLDDT':'pLDDT ↑'}
for ax,keys,title in zip(axs,[['CDC_F8_severe_vs_moderate','CDC_F9_severe_vs_moderate'],['CDC_F8_all','CDC_F9_all'],['ClinGen_F8_all','ClinGen_F9_all']],['A  Primary: severe/moderate','B  Descriptive: severe/other','C  Curated assertions']):
 rows=[]
 for idx,key in enumerate(keys):
  for ix,sc in enumerate(scores):
   w=a[(a.group==key)&(a.score==sc)].iloc[0];y=7-idx*4.7-ix;ax.errorbar(w.AUROC,y,xerr=[[w.AUROC-w.lcl],[w.ucl-w.AUROC]],fmt='o',color=colors[ix],capsize=2,ms=5);rows.append((y,('F8' if idx==0 else 'F9')+' '+names[sc]))
 ax.axvline(.5,ls=':',color='#888');ax.set_title(title,fontsize=10,fontweight='bold');ax.set_xlim(.25,1.02);ax.set_ylim(-1.3,8);ax.set_yticks([y for y,_ in rows],labels=[s for _,s in rows]);ax.set_xlabel('AUROC' if ax is axs[-1] else '');ax.grid(axis='x',alpha=.2)
fig.tight_layout();fig.savefig(F/'Figure_2_Endpoints.png',dpi=250,bbox_inches='tight');fig.savefig(F/'Figure_2_Endpoints.pdf',bbox_inches='tight');plt.close(fig)
# Figure 3 actual selected assays. ND shown in separate panel, not plotted as 0.
fig,axs=plt.subplots(1,2,figsize=(8.6,3.8))
q=f[f.status.eq('quantified')];axs[0].scatter(q.am_pathogenicity,q.activity_pct_WT,color='#1d5a72',s=25)
axs[0].set(xlabel='AlphaMissense (higher = greater predicted effect)',ylabel='FVIII activity (% wild type)',title='A  FVIII, 16 quantified variants')
for cls,sub in fix.groupby('damage_rank'):axs[1].scatter(sub.am_pathogenicity,np.full(len(sub),cls),s=30,color='#1d5a72')
rr=fix[fix.protein_variant.eq('G349E')].iloc[0];axs[1].annotate('G349E',(rr.am_pathogenicity,rr.damage_rank),xytext=(.42,1.7),arrowprops={'arrowstyle':'-'},fontsize=9)
axs[1].set(xlabel='AlphaMissense (higher = greater predicted effect)',title='B  FIX, 9 selected variants',yticks=[0,1,2],yticklabels=['Mild-range','Moderate-range','Undetectable'],ylim=(-.3,2.35))
fig.tight_layout();fig.savefig(F/'Figure_3_Assays.png',dpi=250,bbox_inches='tight');fig.savefig(F/'Figure_3_Assays.pdf',bbox_inches='tight');plt.close(fig)
print(pd.DataFrame(flow).to_string(index=False));print(pd.DataFrame(within).query('endpoint=="severe_vs_moderate"').to_string(index=False));print(pd.DataFrame(stats).to_string(index=False));print(pd.DataFrame(loo).groupby('score').rho.agg(['min','max']))
