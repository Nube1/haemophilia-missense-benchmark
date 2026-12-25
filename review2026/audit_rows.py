"""Private statistical provenance audit. Requires original authorized workbooks/feeds.
No names/individual records, free-text clinical comments or patient linkage exported.
Not intended for public redistribution without data-use review.
"""
from pathlib import Path
import re,xml.etree.ElementTree as ET,itertools,json
import pandas as pd,numpy as np
R=Path(__file__).resolve().parent.parent;P=Path(__file__).parent;O=P/'private_audit';O.mkdir(exist_ok=True)
C=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
A=dict(zip('Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val'.split(),'ARNDCQEGHILKMFPSTWYV'))
tx={'F8':'NM_000132.4','F9':'NM_000133.4','VWF':'NM_000552.5'}
old={'F8':'NM_000132.3','F9':'NM_000133.3','VWF':'NM_000552.3'}
off={'F8':19,'F9':46}
snv=pd.read_csv(R/'peer_revision/results/revel_observed_snv_matches.csv')
b=pd.read_csv(R/'peer_revision/results/matched_benchmark_variants.csv')
v=pd.read_csv(R/'closure/results/cdc_variant_severity.csv')
def calc(g,c):
 path=R/('closure/inputs/'+g+'_v4.gb' if g!='VWF' else 'audit_extension/inputs/VWF.gb')
 s=path.read_text();i,j=map(int,re.search(r'^     CDS\s+(\d+)\.\.(\d+)',s,re.M).groups());seq=''.join(re.findall('[acgt]+',s.split('\nORIGIN')[1].split('//')[0])).upper()[i-1:j]
 m=re.fullmatch(r'c\.(\d+)([ACGT])>([ACGT])',str(c).strip())
 if not m:return '', 'noncanonical_coding_snv'
 p=int(m[1])-1
 if p<0 or p>=len(seq) or seq[p]!=m[2]:return '', 'reference_mismatch'
 q=p//3*3;a=seq[q:q+3];z=a[:p%3]+m[3]+a[p%3+1:];aa,bb=C[a],C[z]
 if aa==bb or '*' in (aa,bb):return '', 'not_missense'
 return f'{aa}{p//3+1}{bb}','mapped'
def hgvs(m):
 h=re.fullmatch(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?',str(m).strip())
 return f'{A.get(h[1])}{h[2]}{A.get(h[3])}' if h else ''
out=[]
for g,file,c,p,m,coord in [('F8','CHAMP','HGVS cDNA','HGVS Protein','Mature Protein','hg19 Coordinates'),('F9','CHBMP','HGVS cDNA Name','HGVS Protein Name','Mature Protein Change','hg19 Nucleotide No.')]:
 d=pd.read_excel(R/'closure/inputs'/f'{file}.xlsx',sheet_name=file+' Variant List',dtype=str).fillna('')
 flags=[next(k for k in d if k.startswith(i) and 'Reported' not in k) for i in ['Mild','Moderate','Severe']]
 report=next(k for k in d if k.startswith('Reported'))
 for i,r in d.iterrows():
  if r['Variant Type']!='Missense':continue
  mut,status=calc(g,r[c])
  if status=='mapped' and mut!=hgvs(r[p]):status='protein_name_disagreement'
  if status=='mapped' and any(r[k].strip().upper() not in ('','X') for k in flags):status='ambiguous_flag'
  out.append(dict(dataset='CDC',gene=g,source_id=f'{file} Variant List row {i+2}',source_transcript=tx[g],mapped_transcript=tx[g],cdna=r[c],source_protein=r[p],source_mature_protein=r[m],source_coordinate=r[coord],source_assembly='GRCh37/hg19',mutation=mut,mapping_status=status,original_label=r[report],mild=r[flags[0]],moderate=r[flags[1]],severe=r[flags[2]]))
cl=pd.read_csv(R/'closure/results/clingen_assertion_matches.csv').fillna('')
for i,r in cl.iterrows():
 out.append(dict(dataset='ClinGen',gene=r.gene,source_id=r.source_link,source_transcript=r.cdna.split(':')[0],mapped_transcript=tx[r.gene],cdna=r.cdna.split(':')[-1],source_protein=r.mutation,source_coordinate=r.grch37,source_assembly='GRCh37 (when supplied)',mutation=r.mutation,mapping_status='mapped_assertion',original_label=r.assertion,evidence_codes=r.evidence_codes))
ns={'a':'http://www.w3.org/2005/Atom'}
for g,name in [('F8','lovd_api2.txt'),('F9','lovd_F9.xml'),('VWF','lovd_VWF.xml')]:
 for i,e in enumerate(ET.parse(R/'audit_extension/inputs'/name).findall('a:entry',ns)):
  z=dict(x.strip().split(':',1) for x in e.findtext('a:content',default='',namespaces=ns).splitlines() if ':' in x)
  c=z.get('Variant/DNA','');mt=z.get('position_mRNA','');mut,status=calc(g,c) if mt.startswith(old[g]+':') else ('','other_transcript')
  out.append(dict(dataset='LOVD',gene=g,source_id=f'{name} entry {i+1}',source_transcript=mt.split(':')[0],mapped_transcript=tx[g],cdna=c,source_protein=z.get('Variant/Protein',''),source_coordinate=z.get('position_genomic',''),source_assembly='source assembly not assumed',mutation=mut,mapping_status=status,original_label=z.get('effect_reported',''),concluded_label=z.get('effect_concluded','')))
q=pd.DataFrame(out);q=q.merge(snv.rename(columns={'position_1based':'verified_hg19_pos','ref':'hg19_ref','alt':'hg19_alt'}),on=['dataset','gene','mutation','cdna'],how='left',validate='many_to_one')
q=q.merge(v[['gene','mutation','n_flags','cdna_rows']].assign(dataset='CDC'),on=['dataset','gene','mutation'],how='left',validate='many_to_one')
scorecols=['dataset','gene','mutation','label','AlphaMissense','pLDDT','BLOSUM_damage','REVEL','revel_score_disagreement']
q=q.merge(b[scorecols].rename(columns={'REVEL':'substitution_REVEL','BLOSUM_damage':'substitution_BLOSUM'}),on=['dataset','gene','mutation'],how='left',validate='many_to_one')
q['benchmark_status']=np.where(~q.mapping_status.isin(['mapped','mapped_assertion']),q.mapping_status,np.where(q.label.isna(),'excluded_missing_conflicting_or_nonbinary_label',np.where(q.substitution_REVEL.isna()|q.AlphaMissense.isna()|q.substitution_BLOSUM.isna()|((q.gene!='VWF')&q.pLDDT.isna()),'excluded_predictor_mapping','complete_case')))
q['primary_CDC_status']=np.where(q.dataset!='CDC','not_CDC',np.where(q.benchmark_status!='complete_case',q.benchmark_status,np.where(q.mild.eq('X'),'mild_sensitivity_only','check_collapsed_category')))
# True eligibility keyed by final single-category substitution; source rows with no flag may still contribute another row.
primary=b[(b.dataset=='CDC')&~b.mild_flag.eq(True)].dropna(subset=['AlphaMissense','REVEL','pLDDT','BLOSUM_damage'])
s=set(zip(primary.gene,primary.mutation))
q.loc[(q.dataset=='CDC')&q.mapping_status.eq('mapped')&pd.Series([(g,m) in s for g,m in zip(q.gene,q.mutation)],index=q.index),'primary_CDC_status']='included_collapsed_substitution'
q['coordinate_assembly']='GRCh37/hg19 (1-based when verified)'
q.to_csv(O/'statistical_row_trace.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print(q.groupby(['dataset','gene','mapping_status']).size().to_string())
