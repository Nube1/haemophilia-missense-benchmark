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
