#!/usr/bin/env python3
"""CB024 R1 donor selection and sampling stage only.

Stops before selection when any frozen gate fails. Never runs models.
"""
from __future__ import annotations
import gzip, hashlib, json, os, platform, resource, shutil, sys, tempfile, time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import h5py, numpy as np, pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT/'src'))
from cellboundary.aida import read_h5_column, sample_cells
from cellboundary.data import sha256
OUT=ROOT/'experiments/CB-024-R1-aida-confirmatory'; DATA=ROOT/'data/raw/cb024_r1'
ASSET=ROOT/'data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad'
PREREG=ROOT/'docs/preregistrations/cb024_r1_aida_confirmatory.md'
ALLOC={'JP':10,'KR':11,'SG':22,'TH':4}; SEED=20261222; CAP=12
CLASSES=['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes','FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
MAP={'naive_B':'B cells','memory_B_unknown':'B cells','atypical_B':'B cells','B_unknown':'B cells','memory_B_IGHMhi':'B cells','memory_B_IGHMlo':'B cells','CD4+_T_naive':'CD4 T cells','CD4+_T_cm':'CD4 T cells','CD4+_T_em':'CD4 T cells','Treg':'CD4 T cells','CD4+_T_cyt':'CD4 T cells','CD4+_T_unknown':'CD4 T cells','CD8+_T_naive':'CD8 T cells','CD8+_T_GZMBhi':'CD8 T cells','CD8+_T_GZMKhi':'CD8 T cells','CD8+_T_unknown':'CD8 T cells','CD16+_NK':'NK cells','CD56+_NK':'NK cells','NK_unknown':'NK cells','CD14+_Monocyte':'CD14 monocytes','CD16+_Monocyte':'FCGR3A monocytes','cDC2':'dendritic cells','cDC1':'dendritic cells','pDC':'dendritic cells','DC_SIGLEC6hi':'dendritic cells','Platelet':'platelet or megakaryocyte lineage'}
EXCLUDED=['T_unknown','Myeloid_unknown','MAIT','gdT_GZMKhi','gdT_GZMBhi','ILC','dnT','Plasma_Cell','CD34_HSPC']
FIELDS={'donor_id':'donor_id','country':'Country','population_group':'self_reported_ethnicity','sample_id':'sample_id','library_id':'library_id','author_label':'author_cell_type','cell_type':'cell_type','cell_type_ontology_term_id':'cell_type_ontology_term_id','disease':'disease','sex':'sex','age':'development_stage','assay':'assay','tissue':'tissue','is_primary_data':'is_primary_data'}
CONTROLS={'LONZA3038016','LONZA3038099','LONZA3038097','LONZA3038306','LONZA3061635','LONZA3030004'}
FROZEN_HASHES={
 'data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad':'9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e',
 'docs/preregistrations/cb024_r1_aida_confirmatory.md':'c184c106e1f57bfd780aede6ce8667cab5299c3c91b18cf494257756903abf68',
 'experiments/CB-024-R1-aida-confirmatory/label_gate.json':'c75cd1f0dbafd32ace70eef4e7fd1bf29e78187ff961c86f383f4779be4c837b',
 'data/raw/cb010/best_model.pt':'56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41',
 'data/raw/cb010/vocab.json':'9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c',
 'data/raw/cb010/args.json':'1e7f50dd1229e9901a330e6ca1b6d1810748bfe37bca396a30407f742f50942c',
 'data/raw/cb004/Geneformer-V1-10M_model.safetensors':'a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14',
 'data/raw/cb004/Geneformer-V1-10M_config.json':'9cf69ca3bdb0215c4188b54c451b6f02adfe68b8f66011a57d0f32845133fd4b',
 'data/raw/cb004/geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl':'ab9dc40973fa5224d77b793e2fd114cacf3d08423ed9c4c49caf0ba9c7f218f1',
 'data/raw/cb004/geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl':'b3b589bb5ec75040d05fc44dd6bf0184cf87f3c362cf158d196a6ed3b7fe5f39',
 'data/raw/cb004/geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl':'eac0fb0b3007267871b6305ac0003ceba19d4f28d85686cb9067ecf142787869'}
FREE_FLOOR=107374182400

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
def rank_key(donor): return hashlib.sha256(f'{SEED}{donor}'.encode()).hexdigest()
def select_country(pool,target):
 """Exact R1 strata cycle. Pool rows are dicts with donor_id population_group sex library_set rank."""
 strata=defaultdict(list)
 for row in sorted(pool,key=lambda r:(r['rank'],r['donor_id'])):
  strata[(row['population_group'],row['sex'])].append(dict(row))
 keys=sorted(strata); occupied=set(); chosen=[]; reserve=[]
 while len(chosen)<target:
  progressed=False
  for key in keys:
   if len(chosen)>=target: break
   queue=strata[key]
   while queue and tuple(queue[0]['library_set']) in occupied:
    reserve.append(queue.pop(0)['donor_id'])
   if queue:
    row=queue.pop(0); chosen.append(row['donor_id']); occupied.add(tuple(row['library_set'])); progressed=True
  if not progressed: break
 remaining=[r['donor_id'] for r in sorted(pool,key=lambda r:(r['rank'],r['donor_id'])) if r['donor_id'] not in chosen]
 return chosen,remaining,keys,reserve

def main():
 started=time.time(); OUT.mkdir(parents=True,exist_ok=True)
 if (OUT/'sampling_manifest.csv.gz').exists(): raise SystemExit('CB024 R1 already sampled refusing overwrite')
 caps=json.loads((ROOT/'configs/compute_limits.json').read_text())
 free_before=shutil.disk_usage(ROOT).free
 resource_use={'experiment_id':'CB-025','stage':'CB024_R1_sampling','date_africa_nairobi':datetime.now(timezone.utc).astimezone().date().isoformat(),'opening_known_minimum_compute_seconds':313.539,'opening_known_sources':['CB024 gate 283.403 seconds','CB024 R1 planning 30.136 seconds'],'opening_balance_complete':False,'opening_balance_note':'Other CellBoundary work on this calendar day has no unified resource_use. Known minimum is not presented as complete cumulative use.','model_seconds':0,'paid_api_spend_usd':0,'total_spend_usd':0,'stage_projections_seconds':{'metadata_and_selection':900,'sampling_and_counts':900,'review':900,'model_execution':0},'caps':caps,'free_disk_bytes_before':free_before,'free_disk_floor_bytes':FREE_FLOOR}
 write_json(OUT/'sampling_run_record.json',resource_use)
 hashes={p:sha256(ROOT/p) for p in FROZEN_HASHES}
 mismatches={p:{'expected':FROZEN_HASHES[p],'actual':hashes[p]} for p in hashes if hashes[p]!=FROZEN_HASHES[p]}
 execution={'experiment_id':'CB-025','target_experiment':'CB-024-R1','stage':'sampling_only','model_execution_authorized':False,'preregistration_sha256':hashes[str(PREREG.relative_to(ROOT))],'label_gate_sha256':hashes['experiments/CB-024-R1-aida-confirmatory/label_gate.json'],'frozen_hashes':hashes,'hash_mismatches':mismatches,'code_hashes':{'scripts/prepare_cb024_r1.py':sha256(Path(__file__)),'src/cellboundary/aida.py':sha256(ROOT/'src/cellboundary/aida.py')},'monte_carlo_stream_mapping':{'bootstrap':'NumPy PCG64 seed 20261222 donor indices generated once for both endpoints','sign_flip':'separate NumPy PCG64 seed 20261222 sign assignments shared by both endpoints','sampling':'sample_cells donor sorted then broad label sorted one NumPy generator seed 20261222'},'environment':{'python':platform.python_version(),'platform':platform.platform(),'numpy':np.__version__,'pandas':pd.__version__},'free_disk_bytes_before':free_before,'performance_inspected':False}
 write_json(OUT/'sampling_run_manifest.json',execution)
 blockers=[]
 if mismatches: blockers.append('frozen hash mismatch')
 if free_before<FREE_FLOOR: blockers.append(f'free disk {free_before} bytes below frozen floor {FREE_FLOOR} bytes')
 if blockers:
  blocked={'experiment_id':'CB-025','status':'STOPPED_BEFORE_DONOR_SELECTION','blockers':blockers,'free_disk_bytes':free_before,'free_disk_gib':free_before/1024**3,'free_disk_floor_bytes':FREE_FLOOR,'shortfall_bytes':max(0,FREE_FLOOR-free_before),'donor_selection_performed':False,'sampling_performed':False,'models_run':False,'performance_inspected':False,'hash_mismatches':mismatches,'runtime_seconds':time.time()-started,'peak_rss_gib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024/1024}
  write_json(OUT/'sampling_blocked.json',blocked)
  atomic(OUT/'sampling_blocked.md',('# CB025 sampling gate\n\nStatus STOPPED_BEFORE_DONOR_SELECTION.\n\n'+'\n'.join('- '+x for x in blockers)+'\n\nNo donor was selected. No cells were sampled. No model was run. No performance was inspected. Free disk must return to at least 107374182400 bytes before selection. No file was deleted to force the gate.\n').encode())
  resource_use['actual_compute_seconds_this_stage']=blocked['runtime_seconds']; resource_use['free_disk_bytes_after']=shutil.disk_usage(ROOT).free; write_json(OUT/'sampling_run_record.json',resource_use)
  print(json.dumps(blocked,indent=2)); return 2
 # Full path retained for a later authorized rerun after disk gate passes.
 prior=set()
 for p in [ROOT/'experiments/CB-015-aida-unseen-pilot/sampling_manifest.csv.gz',ROOT/'experiments/CB-018-cb015-corrected-b-sensitivity/sampling_manifest.csv.gz']:
  prior.update(pd.read_csv(p,usecols=['donor_id']).donor_id.astype(str))
 with h5py.File(ASSET,'r') as h:
  obs,var=h['obs'],h['var']; oi=obs.attrs.get('_index','_index'); vi=var.attrs.get('_index','_index')
  oi=oi.decode() if isinstance(oi,bytes) else oi; vi=vi.decode() if isinstance(vi,bytes) else vi
  meta=pd.DataFrame({'barcode':read_h5_column(obs,oi).astype(str)}); meta.insert(0,'source_row',np.arange(len(meta)))
  for logical,physical in FIELDS.items(): meta[logical]=read_h5_column(obs,physical)
  gene_ids=read_h5_column(var,vi).astype(str).tolist(); gene_names=read_h5_column(var,'feature_name').astype(str).tolist()
  shape=[int(x) for x in h['raw/X'].attrs.get('shape',[])]
 if shape!=[len(meta),len(gene_ids)]: raise SystemExit('raw shape mismatch')
 for c in FIELDS:
  if c!='is_primary_data': meta[c]=meta[c].where(meta[c].notna(),'unknown').astype(str)
 primary=np.array([v is True or str(v).lower()=='true' for v in meta.is_primary_data])
 scope=meta[(~meta.donor_id.isin(CONTROLS))&(meta.disease=='normal')&primary&meta.country.isin(ALLOC)].copy()
 if not all('blood' in x.lower() for x in scope.tissue.unique()): raise SystemExit('tissue gate failed')
 observed=sorted(scope.author_label.unique()); listed=sorted(list(MAP)+EXCLUDED)
 if set(observed)!=set(listed): raise SystemExit('complete label gate failed')
 scope['broad_label']=scope.author_label.map(MAP); mapped=scope[scope.broad_label.notna()].copy()
 if mapped.duplicated(['barcode','sample_id']).any(): raise SystemExit('duplicate barcode sample')
 if (mapped.groupby('sample_id').donor_id.nunique()>1).any(): raise SystemExit('sample maps multiple donors')
 rows=[]
 for donor,g in mapped.groupby('donor_id'):
  counts=g.broad_label.value_counts().to_dict(); samples=sorted(g.sample_id.unique()); libs=sorted(g.library_id.unique())
  consistent=all(g[c].nunique()==1 for c in ['country','population_group','sex','age'])
  present=all(str(x).strip() not in ('','unknown','nan','None') for x in [donor,g.country.iloc[0],g.population_group.iloc[0],g.sex.iloc[0],g.age.iloc[0]]+samples+libs)
  rows.append({'donor_id':donor,'country':g.country.iloc[0],'population_group':g.population_group.iloc[0],'sex':g.sex.iloc[0],'age':g.age.iloc[0],'sample_ids':samples,'library_set':libs,'label_counts':{x:int(counts.get(x,0)) for x in CLASSES},'mapped_cells':int(len(g)),'metadata_consistent':bool(consistent),'metadata_present':bool(present),'prior_cb015_cb018':donor in prior,'rank':rank_key(donor),'eligible':bool(consistent and present and donor not in prior and all(counts.get(x,0)>=5 for x in CLASSES))})
 donors=pd.DataFrame(rows); eligible=donors[donors.eligible].copy()
 # Distinct library sets must be mutually disjoint before selection.
 sets={}
 for r in eligible.itertuples():
  key=tuple(r.library_set)
  if key in sets and set(key)&set(sets[key]): pass
  sets[key]=key
 distinct=list(sets)
 for i,a in enumerate(distinct):
  for b in distinct[i+1:]:
   if set(a)&set(b): raise SystemExit('partial library set overlap stops before selection')
 gate={'experiment_id':'CB-024-R1','label_gate_sha256':hashes['experiments/CB-024-R1-aida-confirmatory/label_gate.json'],'preregistration_sha256':hashes[str(PREREG.relative_to(ROOT))],'asset_sha256':hashes[str(ASSET.relative_to(ROOT))],'allocation':ALLOC,'eligible_pool_by_country':eligible.country.value_counts().sort_index().astype(int).to_dict(),'prior_donors_excluded':sorted(prior),'selection_seed':SEED,'selection_algorithm':'SHA256 seed plus donor rank strata population sex lexicographic cycle library set occupied reserve','performance_inspected':False}
 write_json(OUT/'donor_selection_gate.json',gate)
 selected=[]; reserve={}; detail={}
 for country,target in ALLOC.items():
  pool=eligible[eligible.country==country].to_dict(orient='records')
  chosen,remaining,keys,skipped=select_country(pool,target)
  if len(chosen)!=target: raise SystemExit(f'allocation failed {country}')
  selected.extend(chosen); reserve[country]=remaining; detail[country]={'selected':chosen,'strata_order':[list(x) for x in keys],'moved_to_reserve_for_occupied_library':skipped,'reserve_order_rank':remaining}
 if len(selected)!=47 or len(set(selected))!=47 or set(selected)&prior: raise SystemExit('selected donor gate failed')
 gate.update({'selected_donors':selected,'selection':detail,'reserve_order':reserve}); write_json(OUT/'donor_selection_gate.json',gate)
 summary=donors.copy()
 for c in ['sample_ids','library_set','label_counts']: summary[c]=summary[c].map(lambda x:json.dumps(x,sort_keys=True))
 write_gz(OUT/'donor_summary.csv.gz',summary)
 pool=mapped[mapped.donor_id.isin(selected)].copy(); chosen,sampling=sample_cells(pool,cap=CAP,seed=SEED)
 if len(chosen)>4512 or chosen.donor_id.nunique()!=47: raise SystemExit('sampling gate failed')
 DATA.mkdir(parents=True,exist_ok=True)
 with h5py.File(ASSET,'r') as h:
  raw=h['raw/X']; indptr_all=raw['indptr'][:]; rows_idx=chosen.source_row.values.astype(int)
  starts,stops=indptr_all[rows_idx],indptr_all[rows_idx+1]; lengths=(stops-starts).astype(np.int64)
  indptr=np.zeros(len(rows_idx)+1,dtype=np.int64); indptr[1:]=np.cumsum(lengths)
  indices=np.empty(int(indptr[-1]),dtype=np.int32); data=np.empty(int(indptr[-1]),dtype=np.float64)
  for i,(a,b) in enumerate(zip(starts,stops)):
   if b>a: indices[indptr[i]:indptr[i+1]]=raw['indices'][int(a):int(b)]; data[indptr[i]:indptr[i+1]]=raw['data'][int(a):int(b)]
 if not np.all(np.isfinite(data)) or np.any(data<0) or not np.all(data==np.rint(data)): raise SystemExit('raw integer count gate failed')
 counts=sparse.csr_matrix((data,indices,indptr),shape=(len(rows_idx),len(gene_ids))); counts.sum_duplicates(); counts.eliminate_zeros()
 chosen['detected_genes']=np.diff(counts.indptr); chosen['total_counts']=np.asarray(counts.sum(1)).ravel()
 if np.any(chosen.detected_genes.values==0): raise SystemExit('zero detected genes')
 counts_path=DATA/'selected_counts.npz'; sparse.save_npz(counts_path,counts)
 var_path=DATA/'selected_var.json'; write_json(var_path,{'gene_ids':gene_ids,'gene_names':gene_names})
 cols=['selected_row_index','source_row','barcode','donor_id','country','population_group','sex','age','sample_id','library_id','author_label','broad_label','cell_type','cell_type_ontology_term_id','disease','assay','tissue','is_primary_data','detected_genes','total_counts']
 write_gz(OUT/'sampling_manifest.csv.gz',chosen[cols])
 manifest={'experiment_id':'CB-024-R1','selected_cells':int(len(chosen)),'selected_donors':selected,'allocation':ALLOC,'cells_per_country':chosen.country.value_counts().sort_index().astype(int).to_dict(),'cells_per_donor':chosen.donor_id.value_counts().sort_index().astype(int).to_dict(),'cells_per_label':chosen.broad_label.value_counts().sort_index().astype(int).to_dict(),'sampling':sampling,'selected_counts_path':str(counts_path.relative_to(ROOT)),'selected_counts_sha256':sha256(counts_path),'selected_var_sha256':sha256(var_path),'sampling_manifest_sha256':sha256(OUT/'sampling_manifest.csv.gz'),'donor_selection_gate_sha256':sha256(OUT/'donor_selection_gate.json'),'label_gate_sha256':gate['label_gate_sha256'],'asset_sha256':gate['asset_sha256'],'licence':'CC BY 4.0 public matrix with attribution','runtime_seconds':time.time()-started,'peak_rss_gib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024/1024,'free_disk_bytes_after':shutil.disk_usage(ROOT).free,'models_run':False,'performance_inspected':False}
 write_json(OUT/'data_manifest.json',manifest); print(json.dumps(manifest,indent=2)); return 0
if __name__=='__main__': raise SystemExit(main())
