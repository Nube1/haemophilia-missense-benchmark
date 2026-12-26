from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).parent;R=P/'results'
f=pd.read_csv(R/'eligibility.csv').set_index('gene')
assert f.loc['F8','primary_complete']==855 and f.loc['F9','primary_complete']==386
assert (f.missing_flags+f.multiple_flags+f.single==f.unique).all()
assert (f.matched_rows-f.collapsed_rows==f.unique).all()
w=pd.read_csv(R/'within_position.csv')
assert len(w)==16 and (w[w.score=='pLDDT'].mean_residue_AUC==.5).all()
assert (w[w.score=='pLDDT'].lcl==.5).all()
a=pd.read_csv(R/'activity_uncertainty.csv')
for subset,n,rho in [('FVIII quantified',16,.4058823529411764),('FVIII ordered including ND',19,.5623910267009631),('FIX ordinal',9,.8571593913749196)]:
 t=a[(a.subset==subset)&(a.score=='am_pathogenicity')].iloc[0]
 assert t.n==n and np.isclose(t.rho,rho) and t.lcl<=t.rho<=t.ucl
z=pd.read_csv(R/'fix_leave_one_out.csv');assert len(z)==27 and z.omitted.nunique()==9
assert np.isclose(z[z.score=='am_pathogenicity'].rho.min(),.824786,atol=1e-6)
for i in range(1,4):assert any((P/'figures').glob(f'Figure_{i}_*.pdf'))
print('Revision checks passed: eligibility, negative control, selected assay rank metrics, leave-one-out, figures.')

# --- v1.2 structural feature benchmark (supplement S7) ---
b=pd.read_csv(R/'structural_feature_benchmark.csv')
all_=b[b.analysis=='all substitutions'].set_index(['gene','feature']).AUROC
# the published four scores must reproduce Table 1 exactly from the same trace
for key,want in [(('F8','AM'),.594),(('F8','REVEL'),.556),(('F8','BLOSUM_damage'),.524),(('F8','plddt'),.554),
                 (('F9','AM'),.621),(('F9','REVEL'),.586),(('F9','BLOSUM_damage'),.577),(('F9','plddt'),.547)]:
    assert np.isclose(all_[key],want,atol=5e-4),(key,all_[key],want)
wp=b[b.analysis=='within position'].set_index(['gene','feature'])
for key,want in [(('F8','AM'),.546),(('F9','AM'),.622)]:
    assert np.isclose(wp.AUROC[key],want,atol=5e-4),(key,wp.AUROC[key],want)
# residue-level features carry no within-position information, by construction
for g in ('F8','F9'):
    for f in ('plddt','rsa','gly_lost'):
        assert (wp.loc[(g,f),['AUROC','lo','hi']]==.5).all(),(g,f)
m=pd.read_csv(R/'model_cross_validation.csv').set_index(['gene','feature_set'])
assert np.isclose(m.CV_AUROC[('F8','combined')],.600,atol=5e-4)
assert np.isclose(m.CV_AUROC[('F9','combined')],.544,atol=5e-4)
# out-of-fold must sit below the apparent fit, and permuted labels must return to chance
assert (m.in_sample>=m.CV_AUROC).all()
for g in ('F8','F9'):
    assert abs(float(m.permuted_label_CV[(g,'combined')].split(' ')[0])-.5)<.05
assert (P/'figures'/'Figure_5_Structure_vs_scores.png').exists()
print('Structural benchmark checks passed: published AUROCs reproduced, within-position negative controls at 0.500, cross-validated models below apparent fit, permuted labels at chance.')

# --- v1.3 paired differences re-estimated with 20,000 draws in ten runs (supplement S8) ---
s=pd.read_csv(R/'paired_difference_stability.csv')
assert len(s)==66 and set(s.draws)=={20000,200000}
pooled=s[s.run=='pooled'].set_index(['gene','comparator'])
# pooled intervals as printed in Table 1, panel A
for key,d,lo,hi in [(('F8','REVEL'),.038,-.002,.078),(('F8','BLOSUM_damage'),.071,.025,.115),(('F8','pLDDT'),.041,-.008,.089),
                    (('F9','REVEL'),.034,-.020,.089),(('F9','BLOSUM_damage'),.044,-.025,.114),(('F9','pLDDT'),.074,.001,.147)]:
    r=pooled.loc[key]
    assert np.isclose(r.delta_AUC,d,atol=5e-4) and np.isclose(r.lcl,lo,atol=5e-4) and np.isclose(r.ucl,hi,atol=5e-4),(key,r.delta_AUC,r.lcl,r.ucl)
# the F8 and F9 intervals for REVEL include zero in every one of the ten runs
for g in ('F8','F9'):
    runs=s[(s.gene==g)&(s.comparator=='REVEL')&(s.run!='pooled')]
    assert len(runs)==10 and (runs.lcl<0).all() and (runs.ucl>0).all(),g
c=pd.read_csv(R/'paired_difference_draw_count_check.csv').iloc[0]
# at 2,500 draws the F8 lower limit is negative on average and positive only in a minority of runs
assert c.draws==2500 and c.runs==200 and c.lcl_mean<0 and c.share_of_runs_with_lcl_above_zero<.5
print('Paired-difference checks passed: pooled intervals match Table 1, the REVEL intervals include zero in all ten runs.')

# --- v1.4 burial and packing from the reference models against crystal structures ---
t=pd.read_csv(R/'model_vs_crystal_burial.csv').set_index(['gene','comparison','residue_set'])
d=pd.read_csv(R/'model_burial_by_confidence.csv').set_index(['gene','pLDDT_band'])
assert len(t)==17 and len(d)==12
assert d.residues[('F8','all residues')]==2351 and d.residues[('F9','all residues')]==461
for g in ('F8','F9'):
    assert d.loc[g].residues[['below 50','50 to 70','70 to 90','90 and above']].sum()==d.residues[(g,'all residues')]
# values quoted in the README
for key,col,want in [(('F8','model vs 2R7E','pLDDT 70 and above'),'spearman_rsa',.831),(('F8','2R7E vs 3CDZ','all observed in both'),'spearman_rsa',.817),
                     (('F9','model vs 1RFN','pLDDT 70 and above'),'spearman_rsa',.952),(('F9','1RFN vs 3LC3','all observed in both'),'spearman_rsa',.963),
                     (('F8','model vs 2R7E','pLDDT below 50'),'spearman_rsa',.003)]:
    assert np.isclose(t.loc[key,col],want,atol=5e-4),(key,t.loc[key,col],want)
assert d.residues[('F8','below 50')]==1082 and d.share_buried[('F8','below 50')]<.01
assert d.in_either_crystal[('F8','70 and above')]==d.residues[('F8','70 and above')]==1183
assert np.isclose(d.spearman_pLDDT_burial[('F8','all residues')],.796,atol=5e-4) and np.isclose(d.spearman_pLDDT_packing[('F8','all residues')],.848,atol=5e-4)
# every point estimate lies inside its own interval, and the below-50 interval for F8 includes zero
assert ((t.rsa_lo<=t.spearman_rsa)&(t.spearman_rsa<=t.rsa_hi)&(t.packing_lo<=t.spearman_packing)&(t.spearman_packing<=t.packing_hi)).all()
low=t.loc[('F8','model vs 2R7E','pLDDT below 50')]; assert low.rsa_lo<0<low.rsa_hi
assert (P/'figures'/'Figure_S3_Model_vs_crystal.png').exists()
print('Model-against-crystal checks passed: band counts add up, quoted correlations match, agreement below pLDDT 50 is indistinguishable from zero.')

# --- v1.5 structural benchmark on confidently predicted and crystal-observed residues ---
n=pd.read_csv(R/'cohort_by_confidence.csv').set_index(['gene','pLDDT_band'])
q=pd.read_csv(R/'confident_residue_benchmark.csv').set_index(['gene','residue_set','feature'])
v=pd.read_csv(R/'confident_residue_models.csv').set_index(['gene','residue_set','feature_set'])
e=pd.read_csv(R/'confident_residue_paired_differences.csv').set_index(['gene','residue_set','comparator'])
for g,tot in (('F8',855),('F9',386)):
    assert n.loc[(g,'all'),['severe','moderate']].sum()==tot
    assert n.loc[g].loc[['below 50','50 to 70','70 to 90','90 and above'],['severe','moderate']].values.sum()==tot
assert n.loc[('F8','70 and above'),['severe','moderate']].sum()==798 and n.loc[('F9','70 and above'),['severe','moderate']].sum()==323
# on all substitutions the subset script must return the published single-feature AUROCs and models
for (g,f),want in all_.items():
    assert np.isclose(q.AUROC[(g,'all substitutions',f)],want,atol=5e-4),(g,f)
for g in ('F8','F9'):
    for fs in ('published 4 scores','combined'):
        assert np.isclose(v.CV_AUROC[(g,'all substitutions',fs)],m.CV_AUROC[(g,fs)],atol=5e-4),(g,fs)
# and the pooled paired differences of Table 1, panel A
for (g,c),r in pooled.iterrows():
    if c in ('REVEL','pLDDT'):
        x=e.loc[(g,'all substitutions',{'REVEL':'REVEL','pLDDT':'plddt'}[c])]
        assert np.isclose(x.AM_minus,r.delta_AUC,atol=5e-4) and np.isclose(x.lcl,r.lcl,atol=1e-3) and np.isclose(x.ucl,r.ucl,atol=1e-3),(g,c)
# values quoted in the README and supplement S9
for key,want in [(('F8','pLDDT 70 and above','rsa'),(.615,.576,.656)),(('F8','pLDDT 70 and above','AM'),(.608,.568,.648)),
                 (('F8','observed in a crystal structure','rsa_crystal'),(.598,.559,.638)),(('F8','observed in a crystal structure','rsa'),(.619,.581,.658)),
                 (('F9','pLDDT 70 and above','AM'),(.615,.549,.681)),(('F9','pLDDT 70 and above','rsa'),(.512,.448,.575)),
                 (('F8','pLDDT below 70','AM'),(.381,.241,.524))]:
    assert np.allclose(q.loc[key,['AUROC','lo','hi']].astype(float),want,atol=5e-4),(key,q.loc[key,['AUROC','lo','hi']].tolist())
for key,want in [(('F8','pLDDT 70 and above','combined'),(.621,.582,.657)),(('F9','pLDDT 70 and above','combined'),(.558,.496,.624))]:
    assert np.allclose(v.loc[key,['CV_AUROC','lo','hi']].astype(float),want,atol=5e-4),key
for key,want in [(('F8','pLDDT 70 and above','rsa'),(-.007,-.056,.041)),(('F8','observed in a crystal structure','rsa_crystal'),(.006,-.043,.055)),
                 (('F8','pLDDT 70 and above','model: combined'),(-.012,-.046,.021)),(('F9','pLDDT 70 and above','model: combined'),(.057,-.002,.119)),
                 (('F8','pLDDT 70 and above','REVEL'),(.051,.008,.094)),(('F9','pLDDT 70 and above','REVEL'),(.015,-.047,.079))]:
    assert np.allclose(e.loc[key,['AM_minus','lcl','ucl']].astype(float),want,atol=5e-4),(key,e.loc[key,['AM_minus','lcl','ucl']].tolist())
assert (e.draws==200000).all() and (P/'figures'/'Figure_S4_Confident_residues.png').exists()
print('Confident-residue checks passed: full-cohort rows equal the published tables, quoted subset values match.')
