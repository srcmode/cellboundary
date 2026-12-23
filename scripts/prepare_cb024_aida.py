#!/usr/bin/env python3
"""CB024 confirmatory AIDA preparation with complete label gate."""
from __future__ import annotations
import gzip, hashlib, json, os, resource, shutil, sys, tempfile, time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import h5py, numpy as np, pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT/'src'))
from cellboundary.aida import read_h5_column, sample_cells
from cellboundary.data import sha256
OUT=ROOT/'experiments/CB-024-aida-confirmatory'; DATA=ROOT/'data/raw/cb024'
ASSET=ROOT/'data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad'
PREREG=ROOT/'docs/preregistrations/cb024_aida_confirmatory.md'
CLASSES=['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes','FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
MAP={
 'naive_B':'B cells','memory_B_unknown':'B cells','atypical_B':'B cells','B_unknown':'B cells','memory_B_IGHMhi':'B cells','memory_B_IGHMlo':'B cells',
 'CD4+_T_naive':'CD4 T cells','CD4+_T_cm':'CD4 T cells','CD4+_T_em':'CD4 T cells','Treg':'CD4 T cells','CD4+_T_cyt':'CD4 T cells','CD4+_T_unknown':'CD4 T cells',
 'CD8+_T_naive':'CD8 T cells','CD8+_T_GZMBhi':'CD8 T cells','CD8+_T_GZMKhi':'CD8 T cells','CD8+_T_unknown':'CD8 T cells',
 'CD16+_NK':'NK cells','CD56+_NK':'NK cells','NK_unknown':'NK cells','CD14+_Monocyte':'CD14 monocytes','CD16+_Monocyte':'FCGR3A monocytes',
 'cDC2':'dendritic cells','cDC1':'dendritic cells','pDC':'dendritic cells','DC_SIGLEC6hi':'dendritic cells','Platelet':'platelet or megakaryocyte lineage'}
EXCLUDED=['T_unknown','Myeloid_unknown','MAIT','gdT_GZMKhi','gdT_GZMBhi','ILC','dnT','Plasma_Cell','CD34_HSPC']
ALLOC={'JP':18,'KR':18,'SG':16,'TH':8}; SEED=20261222
FIELDS={'donor_id':'donor_id','country':'Country','population_group':'self_reported_ethnicity','sample_id':'sample_id','library_id':'library_id','author_label':'author_cell_type','cell_type':'cell_type','cell_type_ontology_term_id':'cell_type_ontology_term_id','disease':'disease','sex':'sex','age':'development_stage','assay':'assay','tissue':'tissue','is_primary_data':'is_primary_data'}
CONTROLS={'LONZA3038016','LONZA3038099','LONZA3038097','LONZA3038306','LONZA3061635','LONZA3030004'}

def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024/1024
def atomic(path,data):
 path.parent.mkdir(parents=True,exist_ok=True); fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=path.name+'.',suffix='.tmp')
 try:
  with os.fdopen(fd,'wb') as h: h.write(data); h.flush(); os.fsync(h.fileno())
  os.replace(tmp,path)
 except BaseException:
  try: os.unlink(tmp)
  except FileNotFoundError: pass
  raise
def write_json(path,obj): atomic(path,(json.dumps(obj,indent=2,default=str)+'\n').encode())
def write_gz(path,frame):
 raw=frame.to_csv(index=False).encode(); fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=path.name+'.',suffix='.tmp')
 try:
  with os.fdopen(fd,'wb') as h:
   with gzip.GzipFile(filename='',mode='wb',fileobj=h,mtime=0) as gz: gz.write(raw)
   h.flush(); os.fsync(h.fileno())
  os.replace(tmp,path)
 except BaseException:
  try: os.unlink(tmp)
  except FileNotFoundError: pass
  raise

def main():
 started=time.time(); OUT.mkdir(parents=True,exist_ok=True); DATA.mkdir(parents=True,exist_ok=True)
 if (OUT/'data_manifest.json').exists(): raise SystemExit('CB024 already prepared refusing overwrite')
 free=shutil.disk_usage(ROOT).free
 if free<100*1024**3: raise SystemExit(f'resource limit stop free disk {free/1024**3:.2f} GiB below 100 GB floor')
 expected='9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e'
 asset_hash=sha256(ASSET)
 if asset_hash!=expected: raise SystemExit('asset hash mismatch stop')
 prior=set()
 for p in [ROOT/'experiments/CB-015-aida-unseen-pilot/sampling_manifest.csv.gz',ROOT/'experiments/CB-018-cb015-corrected-b-sensitivity/sampling_manifest.csv.gz']:
  prior.update(pd.read_csv(p,usecols=['donor_id']).donor_id.astype(str))
 with h5py.File(ASSET,'r') as h:
  obs,var=h['obs'],h['var']; oi=obs.attrs.get('_index','_index'); vi=var.attrs.get('_index','_index')
  if isinstance(oi,bytes): oi=oi.decode()
  if isinstance(vi,bytes): vi=vi.decode()
  meta=pd.DataFrame({'barcode':read_h5_column(obs,oi).astype(str)}); meta.insert(0,'source_row',np.arange(len(meta)))
  for logical,physical in FIELDS.items(): meta[logical]=read_h5_column(obs,physical)
  gene_ids=read_h5_column(var,vi).astype(str).tolist(); gene_names=read_h5_column(var,'feature_name').astype(str).tolist()
  raw=h['raw/X']; shape=[int(x) for x in raw.attrs.get('shape',[])]
  if shape!=[len(meta),len(gene_ids)]: raise SystemExit('raw shape mismatch')
 for c in FIELDS:
  if c!='is_primary_data': meta[c]=meta[c].where(meta[c].notna(),'unknown').astype(str)
 primary=np.array([v is True or str(v).lower()=='true' for v in meta.is_primary_data])
 # Scope gate before labels. Blood tissue values recorded and checked.
 scope=meta[(~meta.donor_id.isin(CONTROLS))&(meta.disease=='normal')&primary&meta.country.isin(ALLOC)].copy()
 tissue_values=sorted(scope.tissue.unique().tolist())
 # AIDA blood scope. Stop if tissue does not identify blood.
 if not all('blood' in x.lower() for x in tissue_values): raise SystemExit(f'tissue scope gate failed {tissue_values}')
 observed=sorted(scope.author_label.unique().tolist()); listed=sorted(list(MAP)+EXCLUDED)
 unlisted=sorted(set(observed)-set(listed)); absent=sorted(set(listed)-set(observed))
 label_counts=scope.groupby(['country','author_label']).size().reset_index(name='cells')
 label_map={'mapped':MAP,'excluded':EXCLUDED,'classes':CLASSES,'observed_author_labels':observed,'unlisted':unlisted,'listed_absent_in_scope':absent,'counts_by_country':label_counts.to_dict(orient='records'),'preregistration_sha256':sha256(PREREG),'asset_sha256':asset_hash,'performance_inspected':False}
 write_json(OUT/'label_gate.json',label_map)
 if unlisted: raise SystemExit(f'complete label gate failed unlisted {unlisted}')
 scope['broad_label']=scope.author_label.map(MAP)
 mapped=scope[scope.broad_label.notna()].copy(); excluded=scope[scope.broad_label.isna()].copy()
 # class gates
 class_gate={}
 for label in CLASSES:
  g=mapped[mapped.broad_label==label]; donor_counts=g.groupby('donor_id').size()
  class_gate[label]={'cells':int(len(g)),'donors_at_least_5':int((donor_counts>=5).sum()),'pass':bool(len(g)>=500 and (donor_counts>=5).sum()>=30)}
 if not all(v['pass'] for v in class_gate.values()): raise SystemExit(f'class gate failed {class_gate}')
 # donor summary metadata only
 rows=[]
 for donor,g in mapped.groupby('donor_id'):
  counts=g.broad_label.value_counts().to_dict(); samples=sorted(g.sample_id.unique()); libs=sorted(g.library_id.unique())
  consistent=(g.country.nunique()==1 and g.population_group.nunique()==1 and g.sex.nunique()==1 and g.age.nunique()==1)
  present=all(str(x).strip() not in ('','unknown','nan','None') for x in [donor,g.country.iloc[0],g.population_group.iloc[0],g.sex.iloc[0],g.age.iloc[0]]+samples+libs)
  rows.append({'donor_id':donor,'country':g.country.iloc[0],'population_group':g.population_group.iloc[0],'sex':g.sex.iloc[0],'age':g.age.iloc[0],'sample_ids':samples,'library_ids':libs,'label_counts':{x:int(counts.get(x,0)) for x in CLASSES},'mapped_cells':int(len(g)),'metadata_consistent':bool(consistent),'metadata_present':bool(present),'prior_cb015_cb018':donor in prior,'eligible':bool(consistent and present and donor not in prior and all(counts.get(x,0)>=5 for x in CLASSES))})
 donors=pd.DataFrame(rows); eligible=donors[donors.eligible].copy()
 # duplicate barcode sample and sample donor checks in mapped scope
 if mapped.duplicated(['barcode','sample_id']).any(): raise SystemExit('duplicate barcode sample stop')
 if (mapped.groupby('sample_id').donor_id.nunique()>1).any(): raise SystemExit('sample maps multiple donors stop')
 # selection exact prereg. SHA sort then round robin pop sex strata.
 selected=[]; reserve={}; pool_counts={}; used_libs=set(); selection_detail={}
 for country,target in ALLOC.items():
  pool=eligible[eligible.country==country].copy(); pool_counts[country]=int(len(pool))
  pool['rank']=pool.donor_id.map(lambda d:hashlib.sha256(f'{SEED}{d}'.encode()).hexdigest())
  pool=pool.sort_values('rank')
  strata=defaultdict(list)
  for r in pool.itertuples(): strata[(r.population_group,r.sex)].append(r)
  keys=sorted(strata); chosen=[]; skipped_library=[]
  while len(chosen)<target:
   progressed=False
   for key in keys:
    if len(chosen)>=target: break
    queue=strata[key]
    while queue and set(queue[0].library_ids)&used_libs:
     skipped_library.append(queue.pop(0).donor_id)
    if queue:
     r=queue.pop(0); chosen.append(r.donor_id); used_libs.update(r.library_ids); progressed=True
   if not progressed: break
  if len(chosen)!=target:
   write_json(OUT/'infeasible.json',{'country':country,'target':target,'chosen':chosen,'eligible_pool':pool_counts,'class_gate':class_gate,'performance_inspected':False})
   raise SystemExit(f'donor allocation infeasible {country} chosen {len(chosen)} target {target}')
  remaining=[]
  # reserve in SHA order among unselected eligible, regardless strata, recorded before sampling
  remaining=[d for d in pool.donor_id if d not in chosen]
  selected.extend(chosen); reserve[country]=remaining
  selection_detail[country]={'target':target,'eligible_pool':pool_counts[country],'selected':chosen,'skipped_for_library_during_round_robin':skipped_library,'strata':[list(x) for x in keys]}
 if len(selected)!=60 or len(set(selected))!=60 or set(selected)&prior: raise SystemExit('selected donor gate failed')
 sel_summary=donors[donors.donor_id.isin(selected)].copy()
 libs=[x for v in sel_summary.library_ids for x in v]
 if len(libs)!=len(set(libs)): raise SystemExit('selected library overlap')
 samples=[x for v in sel_summary.sample_ids for x in v]
 if len(samples)!=len(set(samples)): raise SystemExit('selected sample overlap')
 summary_out=donors.copy()
 for c in ['sample_ids','library_ids','label_counts']: summary_out[c]=summary_out[c].map(lambda x:json.dumps(x,sort_keys=True))
 write_gz(OUT/'donor_summary.csv.gz',summary_out)
 excluded_frac={}
 for country,g in scope.groupby('country'): excluded_frac[country]={'cells':int(len(g)),'excluded_cells':int(g.broad_label.isna().sum()),'excluded_fraction':float(g.broad_label.isna().mean())}
 gate={'experiment_id':'CB-024','registered_preregistration_sha256':sha256(PREREG),'asset_sha256':asset_hash,'label_gate_sha256':sha256(OUT/'label_gate.json'),'class_gate':class_gate,'tissue_values':tissue_values,'scope_cells':int(len(scope)),'mapped_cells':int(len(mapped)),'excluded_cells':int(len(excluded)),'excluded_by_country':excluded_frac,'prior_donors_excluded':sorted(prior),'eligible_pool_by_country':pool_counts,'allocation':ALLOC,'selection_seed':SEED,'selection_algorithm':'within country SHA256 seed plus donor ID rank then round robin population group and sex strata preserving rank inside stratum skip shared library','selection':selection_detail,'selected_donors':selected,'reserve_order':reserve,'selected_summary':sel_summary.to_dict(orient='records'),'performance_inspected':False,'resource_limits':json.loads((ROOT/'configs/compute_limits.json').read_text()),'free_disk_gib_before':free/1024**3}
 write_json(OUT/'donor_selection_gate.json',gate)
 # sampling only after gate file hashed
 pool=mapped[mapped.donor_id.isin(selected)].copy()
 chosen,sampling=sample_cells(pool,cap=12,seed=SEED)
 if len(chosen)>5760 or chosen.donor_id.nunique()!=60: raise SystemExit('sampling gate failed')
 if chosen.duplicated(['barcode','sample_id']).any(): raise SystemExit('duplicate selected barcode sample')
 # extract counts
 with h5py.File(ASSET,'r') as h:
  raw=h['raw/X']; indptr_all=raw['indptr'][:]; rows_idx=chosen.source_row.values.astype(int)
  starts,stops=indptr_all[rows_idx],indptr_all[rows_idx+1]; lengths=(stops-starts).astype(np.int64)
  indptr=np.zeros(len(rows_idx)+1,dtype=np.int64); indptr[1:]=np.cumsum(lengths)
  indices=np.empty(int(indptr[-1]),dtype=np.int32); data=np.empty(int(indptr[-1]),dtype=np.float64)
  for i,(a,b) in enumerate(zip(starts,stops)):
   if b>a: indices[indptr[i]:indptr[i+1]]=raw['indices'][int(a):int(b)]; data[indptr[i]:indptr[i+1]]=raw['data'][int(a):int(b)]
 if not np.all(np.isfinite(data)) or np.any(data<0) or not np.all(data==np.rint(data)): raise SystemExit('raw counts integer gate failed')
 counts=sparse.csr_matrix((data,indices,indptr),shape=(len(rows_idx),len(gene_ids))); counts.sum_duplicates(); counts.eliminate_zeros()
 chosen['detected_genes_raw']=np.diff(counts.indptr); chosen['total_counts_raw']=np.asarray(counts.sum(1)).ravel()
 if np.any(chosen.detected_genes_raw.values==0): raise SystemExit('zero detected genes selected')
 counts_path=DATA/'selected_counts.npz'; fd,tmp=tempfile.mkstemp(dir=DATA,prefix='selected_counts.',suffix='.npz'); os.close(fd)
 try: sparse.save_npz(tmp,counts); os.replace(tmp,counts_path)
 except BaseException:
  try: os.unlink(tmp)
  except FileNotFoundError: pass
  raise
 var_path=DATA/'selected_var.json'; write_json(var_path,{'gene_ids':gene_ids,'gene_names':gene_names})
 cols=['selected_row_index','source_row','barcode','donor_id','country','population_group','sample_id','library_id','author_label','broad_label','cell_type','cell_type_ontology_term_id','disease','sex','age','assay','tissue','is_primary_data','detected_genes_raw','total_counts_raw']
 write_gz(OUT/'sampling_manifest.csv.gz',chosen[cols])
 manifest={'experiment_id':'CB-024','asset_sha256':asset_hash,'dataset_id':'c838aec3-03ef-4398-b882-0e3912abfff0','dataset_version_id':'f89a12c2-7a3b-415b-ab87-bbc550fe17f4','licence':'CC BY 4.0 public matrix with attribution','selected_cells':int(len(chosen)),'selected_donors':selected,'classes':CLASSES,'selected_counts_path':str(counts_path.relative_to(ROOT)),'selected_counts_sha256':sha256(counts_path),'selected_counts_shape':list(counts.shape),'selected_counts_nnz':int(counts.nnz),'selected_var_sha256':sha256(var_path),'sampling_manifest_sha256':sha256(OUT/'sampling_manifest.csv.gz'),'donor_selection_gate_sha256':sha256(OUT/'donor_selection_gate.json'),'label_gate_sha256':sha256(OUT/'label_gate.json'),'sampling':sampling,'cells_per_donor':chosen.donor_id.value_counts().sort_index().astype(int).to_dict(),'cells_per_label':chosen.broad_label.value_counts().sort_index().astype(int).to_dict(),'cells_per_country':chosen.country.value_counts().sort_index().astype(int).to_dict(),'peak_rss_gib':rss(),'runtime_seconds':time.time()-started,'performance_inspected':False,'full_cohort_extraction':'NO_GO','free_disk_gib_after':shutil.disk_usage(ROOT).free/1024**3}
 write_json(OUT/'data_manifest.json',manifest)
 (OUT/'prepare_run.log').write_text(f"{datetime.now(timezone.utc).isoformat()} prepared cells {len(chosen)} donors 60 performance_inspected False\n")
 print(json.dumps({k:manifest[k] for k in ['selected_cells','cells_per_country','cells_per_label','peak_rss_gib','runtime_seconds','free_disk_gib_after']},indent=2))
if __name__=='__main__': main()
