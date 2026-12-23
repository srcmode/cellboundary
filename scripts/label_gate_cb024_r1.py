#!/usr/bin/env python3
"""Write CB024 R1 complete label gate. Metadata only. No selection."""
from __future__ import annotations
import hashlib, json, sys
from pathlib import Path
import h5py, numpy as np, pandas as pd
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT/'src'))
from cellboundary.aida import read_h5_column
from cellboundary.data import sha256
OUT=ROOT/'experiments/CB-024-R1-aida-confirmatory'
ASSET=ROOT/'data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad'
PREREG=ROOT/'docs/preregistrations/cb024_r1_aida_confirmatory.md'
CLASSES=['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes','FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
MAP={'naive_B':'B cells','memory_B_unknown':'B cells','atypical_B':'B cells','B_unknown':'B cells','memory_B_IGHMhi':'B cells','memory_B_IGHMlo':'B cells','CD4+_T_naive':'CD4 T cells','CD4+_T_cm':'CD4 T cells','CD4+_T_em':'CD4 T cells','Treg':'CD4 T cells','CD4+_T_cyt':'CD4 T cells','CD4+_T_unknown':'CD4 T cells','CD8+_T_naive':'CD8 T cells','CD8+_T_GZMBhi':'CD8 T cells','CD8+_T_GZMKhi':'CD8 T cells','CD8+_T_unknown':'CD8 T cells','CD16+_NK':'NK cells','CD56+_NK':'NK cells','NK_unknown':'NK cells','CD14+_Monocyte':'CD14 monocytes','CD16+_Monocyte':'FCGR3A monocytes','cDC2':'dendritic cells','cDC1':'dendritic cells','pDC':'dendritic cells','DC_SIGLEC6hi':'dendritic cells','Platelet':'platelet or megakaryocyte lineage'}
EXCLUDED=['T_unknown','Myeloid_unknown','MAIT','gdT_GZMKhi','gdT_GZMBhi','ILC','dnT','Plasma_Cell','CD34_HSPC']
CONTROLS={'LONZA3038016','LONZA3038099','LONZA3038097','LONZA3038306','LONZA3061635','LONZA3030004'}
FIELDS={'donor_id':'donor_id','country':'Country','author_label':'author_cell_type','disease':'disease','tissue':'tissue','is_primary_data':'is_primary_data'}
def main():
 with h5py.File(ASSET,'r') as h:
  meta=pd.DataFrame({k:read_h5_column(h['obs'],v) for k,v in FIELDS.items()})
 for c in FIELDS:
  if c!='is_primary_data': meta[c]=meta[c].where(meta[c].notna(),'unknown').astype(str)
 primary=np.array([v is True or str(v).lower()=='true' for v in meta.is_primary_data])
 scope=meta[(~meta.donor_id.isin(CONTROLS))&(meta.disease=='normal')&primary&meta.country.isin(['JP','KR','SG','TH'])].copy()
 if not all('blood' in x.lower() for x in scope.tissue.unique()): raise SystemExit('tissue scope gate failed')
 observed=sorted(scope.author_label.unique()); listed=sorted(list(MAP)+EXCLUDED)
 scope['broad_label']=scope.author_label.map(MAP); mapped=scope[scope.broad_label.notna()]
 class_gate={}
 for label in CLASSES:
  g=mapped[mapped.broad_label==label]; dc=g.groupby('donor_id').size()
  class_gate[label]={'cells':int(len(g)),'donors_at_least_5':int((dc>=5).sum()),'pass':bool(len(g)>=500 and (dc>=5).sum()>=30)}
 excluded_by_country={}; excluded_by_donor={}
 for country,g in scope.groupby('country'):
  excluded_by_country[country]={'cells':int(len(g)),'excluded_cells':int(g.broad_label.isna().sum()),'excluded_fraction':float(g.broad_label.isna().mean())}
 for donor,g in scope.groupby('donor_id'):
  excluded_by_donor[donor]={'country':g.country.iloc[0],'cells':int(len(g)),'excluded_cells':int(g.broad_label.isna().sum()),'excluded_fraction':float(g.broad_label.isna().mean())}
 result={'experiment_id':'CB-024-R1','scope':'normal disease primary blood cells JP KR SG TH after Lonza control exclusion','mapped':MAP,'excluded':EXCLUDED,'classes':CLASSES,'observed_author_labels':observed,'unlisted':sorted(set(observed)-set(listed)),'listed_absent_in_scope':sorted(set(listed)-set(observed)),'author_label_counts_by_country':scope.groupby(['country','author_label']).size().reset_index(name='cells').to_dict(orient='records'),'broad_class_counts_by_country':mapped.groupby(['country','broad_label']).size().reset_index(name='cells').to_dict(orient='records'),'class_gate':class_gate,'excluded_by_country':excluded_by_country,'excluded_by_donor':excluded_by_donor,'asset_sha256':sha256(ASSET),'preregistration_sha256':sha256(PREREG),'donor_selection_performed':False,'sampling_performed':False,'performance_inspected':False}
 if result['unlisted'] or not all(v['pass'] for v in class_gate.values()): raise SystemExit('label gate failed')
 OUT.mkdir(parents=True,exist_ok=True); path=OUT/'label_gate.json'; path.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'label_gate_sha256':sha256(path),'observed':len(observed),'unlisted':result['unlisted'],'class_gate_pass':all(v['pass'] for v in class_gate.values())},indent=2))
if __name__=='__main__': main()
