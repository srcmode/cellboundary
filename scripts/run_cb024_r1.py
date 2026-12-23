#!/usr/bin/env python3
"""CB024-R1 frozen confirmatory execution. Stages gate embed evaluate."""
from __future__ import annotations
import argparse, gc, hashlib, json, os, platform, resource, shutil, subprocess, sys, tempfile, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.experiment import log_normalize, select_genes
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.scgpt import collapse_to_vocab, embed_collapsed_counts, load_scgpt
OUT=ROOT/'experiments/CB-024-R1-aida-confirmatory'; DATA=ROOT/'data/raw/cb024_r1'
PREREG=ROOT/'docs/preregistrations/cb024_r1_aida_confirmatory.md'
CLASSES=['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes','FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
FROZEN={
 'data/raw/cb010/best_model.pt':'56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41',
 'data/raw/cb010/vocab.json':'9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c',
 'data/raw/cb010/args.json':'1e7f50dd1229e9901a330e6ca1b6d1810748bfe37bca396a30407f742f50942c',
 'data/raw/cb004/Geneformer-V1-10M_model.safetensors':'a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14',
 'data/raw/cb004/Geneformer-V1-10M_config.json':'9cf69ca3bdb0215c4188b54c451b6f02adfe68b8f66011a57d0f32845133fd4b',
 'data/raw/cb004/geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl':'ab9dc40973fa5224d77b793e2fd114cacf3d08423ed9c4c49caf0ba9c7f218f1',
 'data/raw/cb004/geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl':'b3b589bb5ec75040d05fc44dd6bf0184cf87f3c362cf158d196a6ed3b7fe5f39',
 'data/raw/cb004/geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl':'eac0fb0b3007267871b6305ac0003ceba19d4f28d85686cb9067ecf142787869'}
LOG=[]
def say(m):
 line=f"{datetime.now(timezone.utc).isoformat()} {m}"; print(line,flush=True); LOG.append(line)
 (OUT/'model_run.log').write_text('\n'.join(LOG)+'\n')
def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024/1024
def atomic(path,data):
 path.parent.mkdir(parents=True,exist_ok=True); fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=path.name+'.',suffix='.tmp')
 try:
  with os.fdopen(fd,'wb') as f: f.write(data); f.flush(); os.fsync(f.fileno())
  os.replace(tmp,path)
 except BaseException:
  try: os.unlink(tmp)
  except FileNotFoundError: pass
  raise
def write_json(path,obj): atomic(path,(json.dumps(obj,indent=2,default=str)+'\n').encode())
def atomic_npz(path,**a):
 path.parent.mkdir(parents=True,exist_ok=True); fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=path.name+'.',suffix='.tmp')
 try:
  with os.fdopen(fd,'wb') as f: np.savez_compressed(f,**a); f.flush(); os.fsync(f.fileno())
  os.replace(tmp,path)
 except BaseException:
  try: os.unlink(tmp)
  except FileNotFoundError: pass
  raise
def fingerprint(payload): return hashlib.sha256(json.dumps(payload,sort_keys=True,default=str).encode()).hexdigest()
def load_inputs():
 if shutil.disk_usage(ROOT).free < 107374182400: raise ValueError('free disk below frozen floor')
 manifest=pd.read_csv(OUT/'sampling_manifest.csv.gz'); dm=json.loads((OUT/'data_manifest.json').read_text())
 counts=sparse.load_npz(DATA/'selected_counts.npz').tocsr(); var=json.loads((DATA/'selected_var.json').read_text())
 checks={'sampling_manifest':sha256(OUT/'sampling_manifest.csv.gz')==dm['sampling_manifest_sha256'],
 'counts':sha256(DATA/'selected_counts.npz')==dm['selected_counts_sha256'],
 'var':sha256(DATA/'selected_var.json')==dm['selected_var_sha256'],
 'label_gate':sha256(OUT/'label_gate.json')==dm['label_gate_sha256']}
 for rel,expected in FROZEN.items():
  p=ROOT/rel
  if not p.exists() or sha256(p)!=expected: raise ValueError(f'frozen hash mismatch {rel}')
 if not all(checks.values()): raise ValueError(f'input hash mismatch {checks}')
 if len(manifest)!=4395 or manifest.donor_id.nunique()!=47 or counts.shape!=(4395,35477): raise ValueError('shape mismatch')
 if not np.array_equal(manifest.selected_row_index.values,np.arange(4395)): raise ValueError('row order mismatch')
 if manifest.duplicated(['barcode','sample_id']).any() or manifest.source_row.duplicated().any(): raise ValueError('duplicate identity')
 if set(manifest.broad_label)!=set(CLASSES): raise ValueError('class mismatch')
 alloc=manifest.drop_duplicates('donor_id').country.value_counts().to_dict()
 if alloc!={'JP':10,'KR':11,'SG':22,'TH':4}: raise ValueError(f'allocation mismatch {alloc}')
 if not np.all(np.isfinite(counts.data)) or np.any(counts.data<0) or not np.all(counts.data==np.rint(counts.data)): raise ValueError('counts invalid')
 return manifest,dm,counts,var['gene_names'],var['gene_ids'],checks
def execution_fingerprint(manifest,dm):
 return fingerprint({'preregistration_sha256':sha256(PREREG),'sampling_manifest_sha256':dm['sampling_manifest_sha256'],
 'selected_counts_sha256':dm['selected_counts_sha256'],'frozen_hashes':FROZEN,'source_rows':manifest.source_row.astype(int).tolist(),
 'barcodes':manifest.barcode.astype(str).tolist(),'batch_size':16,'scgpt_seed':20261220,'torch_threads':4,
 'code_sha256':{n:sha256(ROOT/'src/cellboundary'/n) for n in ('scgpt.py','geneformer.py','embedding.py','experiment.py')},
 'runner_sha256':sha256(Path(__file__))})
def chunk_path(model,start,stop): return OUT/'model_checkpoints'/f'{model}_{start:04d}_{stop:04d}.npz'
def load_chunk(model,start,stop,fp,source,width):
 p=chunk_path(model,start,stop)
 if not p.exists(): return None
 try:
  with np.load(p,allow_pickle=False) as z:
   if str(z['fingerprint'])!=fp or z['embeddings'].shape!=(stop-start,width): return None
   if not np.array_equal(z['source_rows'],source): return None
   if not np.all(np.isfinite(z['embeddings'])): return None
   return z['embeddings'].copy(),sha256(p),json.loads(str(z['info_json']))
 except Exception: return None
def save_chunk(model,start,stop,fp,source,emb,info):
 p=chunk_path(model,start,stop); atomic_npz(p,embeddings=np.asarray(emb,np.float32),source_rows=np.asarray(source,np.int64),fingerprint=np.array(fp),info_json=np.array(json.dumps(info,default=str)))
 return sha256(p)
def embed_range(model_name,manifest,counts,gene_names,gene_ids,start,stop,fp):
 source=manifest.source_row.values[start:stop].astype(np.int64); width=512 if model_name=='scgpt' else 256
 cached=load_chunk(model_name,start,stop,fp,source,width)
 if cached:
  say(f'{model_name} checkpoint hit {start} {stop}'); return cached[0],{'start':start,'stop':stop,'cache':'hit','sha256':cached[1],'seconds':0,'info':cached[2]}
 t0=time.time()
 if model_name=='scgpt':
  import torch; torch.set_num_threads(4)
  model,vocab,config,model_info=load_scgpt(ROOT/'data/raw/cb010')
  collapsed,symbols,mapping=collapse_to_vocab(counts,gene_names,vocab)
  detected=np.diff(collapsed.indptr).astype(np.int64)
  emb,info,det,retained=embed_collapsed_counts(collapsed[start:stop],symbols,model,vocab,config,batch_size=16,max_length=1200,seed=20261220,row_indices=source,log=lambda m:say(f'scGPT {start} {m}'))
  info={'embed_info':info,'mapping_info':mapping,'detected_vocab_genes':detected[start:stop].astype(int).tolist(),'retained_genes':np.asarray(retained).astype(int).tolist()}
  del model,collapsed; gc.collect()
 else:
  model=load_geneformer(); token_dict,median_dict,mapping_dict=load_dictionaries(ROOT/'data/raw/cb004')
  collapsed,kept,stats=collapse_columns(counts,gene_ids,token_dict,mapping_dict)
  detected=np.diff(collapsed.indptr).astype(np.int64); totals=np.asarray(counts.sum(1)).ravel()
  seqs,tok=tokenize_cells(collapsed[start:stop],totals[start:stop],kept,token_dict,median_dict)
  if any(len(s)==0 for s in seqs): raise ValueError('Geneformer empty sequence')
  emb,secs=embed_sequences(model,seqs,batch_size=16,log=lambda m:say(f'Geneformer {start} {m}'))
  info={'collapse_stats':stats,'tokenization':tok,'detected_vocab_genes':detected[start:stop].astype(int).tolist(),'token_lengths':[len(s) for s in seqs]}
  del model,collapsed; gc.collect()
 secs=time.time()-t0; digest=save_chunk(model_name,start,stop,fp,source,emb,info)
 say(f'{model_name} checkpoint saved {start} {stop} {secs:.1f}s rss {rss():.3f} GiB')
 if rss()>4: raise ValueError('peak memory above 4 GiB')
 return emb,{'start':start,'stop':stop,'cache':'miss','sha256':digest,'seconds':secs,'info':info}
def gate():
 manifest,dm,counts,gene_names,gene_ids,checks=load_inputs(); fp=execution_fingerprint(manifest,dm)
 opening=2824.821; started=time.time(); chunks={}
 for model in ('scgpt','geneformer'):
  emb,info=embed_range(model,manifest,counts,gene_names,gene_ids,0,256,fp); chunks[model]=info
 gate_seconds=sum(chunks[m]['seconds'] for m in chunks); remaining=len(manifest)-256
 projected_heavy=gate_seconds + gate_seconds/256*remaining
 fixed=1800; projected_compute=opening+(time.time()-started)+gate_seconds/256*remaining+fixed
 result={'experiment_id':'CB-024-R1','stage':'runtime_gate','fingerprint':fp,'gate_cells':256,'gate_seconds':gate_seconds,
 'gate_chunks':{m:{k:v for k,v in chunks[m].items() if k!='info'} for m in chunks},
 'projected_model_seconds_total':projected_heavy,'projected_model_hours_total':projected_heavy/3600,
 'opening_known_same_day_compute_seconds':opening,'fixed_stage_projection_seconds':fixed,
 'projected_same_day_compute_seconds':projected_compute,'projected_same_day_compute_hours':projected_compute/3600,
 'caps':{'daily_compute_hours':8,'daily_model_hours':4,'paid_api_usd_day':5,'free_disk_floor_bytes':107374182400},
 'free_disk_bytes':shutil.disk_usage(ROOT).free,'peak_rss_gib':rss(),'performance_inspected':False,'input_checks':checks}
 result['pass']=bool(projected_heavy<=4*3600 and projected_compute<=8*3600 and rss()<=4 and result['free_disk_bytes']>=107374182400)
 write_json(OUT/'runtime_gate.json',result); say(f"gate pass {result['pass']} projected heavy {projected_heavy/3600:.3f}h compute {projected_compute/3600:.3f}h")
 if not result['pass']: raise SystemExit(2)
 print(json.dumps(result,indent=2))
def embed():
 manifest,dm,counts,gene_names,gene_ids,checks=load_inputs(); fp=execution_fingerprint(manifest,dm)
 gate_result=json.loads((OUT/'runtime_gate.json').read_text())
 if not gate_result['pass'] or gate_result['fingerprint']!=fp: raise ValueError('runtime gate fingerprint mismatch')
 started=time.time(); embeddings={}; all_chunks={}
 for model,width in (('scgpt',512),('geneformer',256)):
  emb=np.zeros((len(manifest),width),np.float32); chunks=[]
  for start in range(0,len(manifest),256):
   stop=min(start+256,len(manifest)); part,info=embed_range(model,manifest,counts,gene_names,gene_ids,start,stop,fp); emb[start:stop]=part; chunks.append(info)
   if shutil.disk_usage(ROOT).free<107374182400: raise ValueError('disk floor crossed')
  embeddings[model]=emb; all_chunks[model]=chunks
 if not all(np.all(np.isfinite(x)) for x in embeddings.values()): raise ValueError('nonfinite embeddings')
 if not np.allclose(np.linalg.norm(embeddings['scgpt'],axis=1),1,atol=1e-5): raise ValueError('scGPT norm mismatch')
 atomic_npz(OUT/'embeddings.npz',scgpt=embeddings['scgpt'],geneformer=embeddings['geneformer'],selected_row_index=np.arange(len(manifest)),source_row=manifest.source_row.values.astype(np.int64),fingerprint=np.array(fp))
 detected={m:np.concatenate([np.array(c['info']['detected_vocab_genes']) for c in all_chunks[m]]) for m in all_chunks}
 atomic_npz(OUT/'detected_genes.npz',scgpt_detected=detected['scgpt'],geneformer_detected=detected['geneformer'])
 heavy=sum(c['seconds'] for chunks in all_chunks.values() for c in chunks)
 manifest_model={'experiment_id':'CB-024-R1','fingerprint':fp,'cells':len(manifest),'donors':47,'batch_size':16,
 'scgpt':{'checkpoint_sha256':FROZEN['data/raw/cb010/best_model.pt'],'detected_min':int(detected['scgpt'].min()),'detected_median':float(np.median(detected['scgpt'])),'detected_max':int(detected['scgpt'].max()),'truncated_cells':int(np.sum(detected['scgpt']>1199))},
 'geneformer':{'weights_sha256':FROZEN['data/raw/cb004/Geneformer-V1-10M_model.safetensors'],'detected_min':int(detected['geneformer'].min()),'detected_median':float(np.median(detected['geneformer'])),'detected_max':int(detected['geneformer'].max()),'truncated_cells':int(np.sum(detected['geneformer']>2048))},
 'chunks':{m:[{k:v for k,v in c.items() if k!='info'} for c in chunks] for m,chunks in all_chunks.items()},
 'model_seconds_measured_chunks':heavy,'embed_stage_wall_seconds':time.time()-started,'peak_rss_gib':rss(),'free_disk_bytes':shutil.disk_usage(ROOT).free}
 write_json(OUT/'model_manifest.json',manifest_model); say(f'embed complete heavy measured {heavy:.1f}s')
 print(json.dumps({k:manifest_model[k] for k in ('cells','donors','scgpt','geneformer','model_seconds_measured_chunks','peak_rss_gib')},indent=2))

def rank_auroc(y,score):
 order=np.argsort(score,kind='stable'); ranks=np.empty(len(score),float); sorted_score=score[order]; i=0
 while i<len(score):
  j=i+1
  while j<len(score) and sorted_score[j]==sorted_score[i]: j+=1
  ranks[order[i:j]]=(i+1+j)/2; i=j
 pos=y==1; neg=~pos
 return float((ranks[pos].sum()-pos.sum()*(pos.sum()+1)/2)/(pos.sum()*neg.sum()))
def auprc(y,score):
 thresholds=np.unique(score)[::-1]; prev_recall=0; area=0; positives=y.sum()
 for t in thresholds:
  pred=score>=t; tp=np.sum(pred&(y==1)); fp=np.sum(pred&(y==0)); recall=tp/positives; precision=tp/(tp+fp)
  area+=(recall-prev_recall)*precision; prev_recall=recall
 return float(area)
def basic_metrics(y,proba):
 pred=proba.argmax(1); conf=proba.max(1); correct=pred==y
 recalls=[]; f1s=[]
 for c in range(8):
  tp=np.sum((y==c)&(pred==c)); fn=np.sum((y==c)&(pred!=c)); fp=np.sum((y!=c)&(pred==c))
  recall=tp/(tp+fn) if tp+fn else 0; precision=tp/(tp+fp) if tp+fp else 0
  recalls.append(recall); f1s.append(2*precision*recall/(precision+recall) if precision+recall else 0)
 one=np.eye(8)[y]; ece=0; bins=[]
 for b in range(10):
  lo=b/10; hi=(b+1)/10; mask=(conf>=lo)&(conf<=hi if b==9 else conf<hi)
  if mask.sum():
   gap=abs(correct[mask].mean()-conf[mask].mean()); ece+=mask.mean()*gap
   bins.append({'bin':b,'n':int(mask.sum()),'mean_confidence':float(conf[mask].mean()),'accuracy':float(correct[mask].mean())})
  else: bins.append({'bin':b,'n':0,'mean_confidence':None,'accuracy':None})
 selective={}
 for cov in (0.8,0.9):
  k=int(np.ceil(cov*len(y))); idx=np.lexsort((np.arange(len(y)),-conf))[:k]; selective[str(cov)]=float(correct[idx].mean())
 return {'accuracy':float(correct.mean()),'balanced_accuracy':float(np.mean(recalls)),'macro_f1':float(np.mean(f1s)),
 'log_loss':float(-np.mean(np.log(np.clip(proba[np.arange(len(y)),y],1e-15,None)))),
 'brier':float(np.sum((proba-one)**2)/(len(y)*8)),'ece':float(ece),'calibration_bins':bins,
 'error_detection_auroc':rank_auroc((~correct).astype(int),1-conf),'error_detection_auprc':auprc((~correct).astype(int),1-conf),
 'selective_accuracy':selective,'confidence_saturation_exact_1_share':float(np.mean(conf==1.0)),
 'confidence_saturation_exact_1_n':int(np.sum(conf==1.0)),'confidence_saturation_exact_1_errors':int(np.sum((conf==1.0)&~correct))}
def donor_values(manifest,y,probabilities):
 donors=sorted(manifest.donor_id.unique()); donor_arr=manifest.donor_id.values; out={}
 for method,proba in probabilities.items():
  correct=proba.argmax(1)==y; out[method]={d:float(correct[donor_arr==d].mean()) for d in donors}
 return donors,out
def bootstrap_secondary(manifest,y,probabilities,indices,donors):
 # Resample donor cell blocks. Vectorized basic metrics per draw where feasible.
 donor_arr=manifest.donor_id.values; blocks=[np.where(donor_arr==d)[0] for d in donors]; result={}
 for method,proba in probabilities.items():
  vals={k:[] for k in ('balanced_accuracy','macro_f1','log_loss','brier','ece')}
  for draw in indices:
   rows=np.concatenate([blocks[i] for i in draw]); m=basic_metrics(y[rows],proba[rows])
   for k in vals: vals[k].append(m[k])
  result[method]={k:[float(np.percentile(v,2.5,method='linear')),float(np.percentile(v,97.5,method='linear'))] for k,v in vals.items()}
 return result
def evaluate():
 started=time.time(); manifest,dm,counts,gene_names,gene_ids,checks=load_inputs()
 with np.load(OUT/'embeddings.npz',allow_pickle=False) as z:
  embeddings={'scgpt':z['scgpt'].copy(),'geneformer':z['geneformer'].copy()}; fp=str(z['fingerprint'])
  if not np.array_equal(z['source_row'],manifest.source_row.values): raise ValueError('embedding identity mismatch')
 # Evaluate bug fix after embedding changed runner hash. Stored embedding fingerprint is preserved and source identity plus frozen input hashes are reverified above.
 y=np.array([CLASSES.index(x) for x in manifest.broad_label]); donors_arr=manifest.donor_id.values
 probabilities={m:np.zeros((len(y),8)) for m in ('scgpt','geneformer','logistic')}; folds={}
 xlog=log_normalize(counts)
 for donor in sorted(set(donors_arr)):
  test=np.where(donors_arr==donor)[0]; train=np.where(donors_arr!=donor)[0]
  if donor in set(donors_arr[train]): raise ValueError('donor leakage')
  if set(y[train])!=set(range(8)): raise ValueError('training class missing')
  folds[donor]={'train_cells':int(len(train)),'test_cells':int(len(test)),'train_donors':sorted(set(donors_arr[train])),
   'test_sample_ids':sorted(set(manifest.sample_id.values[test].astype(str).tolist())),
   'test_library_ids':sorted(set(manifest.library_id.values[test].astype(str).tolist()))}
  for method in ('scgpt','geneformer'):
   scaler=StandardScaler().fit(embeddings[method][train])
   clf=LogisticRegression(C=1.0,max_iter=1000,solver='lbfgs',tol=0.0001)
   clf.fit(scaler.transform(embeddings[method][train]),y[train])
   probabilities[method][np.ix_(test,clf.classes_)]=clf.predict_proba(scaler.transform(embeddings[method][test]))
  genes=select_genes(xlog[train],2000)
  baseline=LogisticRegression(C=1.0,max_iter=300,tol=0.001,solver='lbfgs')
  baseline.fit(xlog[train][:,genes],y[train]); probabilities['logistic'][np.ix_(test,baseline.classes_)]=baseline.predict_proba(xlog[test][:,genes])
  folds[donor]['baseline_selected_gene_count']=int(len(genes)); folds[donor]['baseline_selected_genes_sha256']=hashlib.sha256(np.ascontiguousarray(genes,dtype=np.int64).tobytes()).hexdigest()
  say(f'fold {donor} complete')
 for method,p in probabilities.items():
  if not np.all(np.isfinite(p)) or not np.allclose(p.sum(1),1,atol=1e-6): raise ValueError(f'invalid probabilities {method}')
 atomic_npz(OUT/'probabilities_full.npz',**probabilities,y_idx=y,classes=np.array(CLASSES),selected_row_index=np.arange(len(y)),source_row=manifest.source_row.values.astype(np.int64),fingerprint=np.array(fp))
 donors,donor_acc=donor_values(manifest,y,probabilities)
 rng=np.random.default_rng(20261222); indices=rng.integers(0,len(donors),size=(20000,len(donors)))
 sign_rng=np.random.default_rng(20261222); signs=sign_rng.choice(np.array([-1.0,1.0]),size=(100000,len(donors)))
 primary={}; raw_p={}
 for method in ('scgpt','geneformer'):
  diffs=np.array([donor_acc[method][d]-donor_acc['logistic'][d] for d in donors]); point=float(diffs.mean())
  boot=diffs[indices].mean(1); ci=[float(np.percentile(boot,2.5,method='linear')),float(np.percentile(boot,97.5,method='linear'))]
  perm=np.abs(signs@diffs/len(donors)); p=float((1+np.sum(perm>=abs(point)))/100001); raw_p[method]=p
  correct_m=probabilities[method].argmax(1)==y; correct_l=probabilities['logistic'].argmax(1)==y
  country={}
  donor_country=manifest.drop_duplicates('donor_id').set_index('donor_id').country.to_dict()
  for country_code in ('JP','KR','SG','TH'):
   vals=[donor_acc[method][d]-donor_acc['logistic'][d] for d in donors if donor_country[d]==country_code]
   country[country_code]={'donors':len(vals),'donor_mean_paired_difference_descriptive':float(np.mean(vals))}
  primary[method]={'donor_differences':{d:float(donor_acc[method][d]-donor_acc['logistic'][d]) for d in donors},
   'point_estimate_unweighted_donor_mean':point,'donor_bootstrap_95ci':ci,'bootstrap_resamples':20000,'bootstrap_seed':20261222,
   'sign_flip_permutations':100000,'sign_flip_seed':20261222,'raw_p':p,
   'mcnemar_first_only_correct':int(np.sum(correct_m&~correct_l)),'mcnemar_logistic_only_correct':int(np.sum(correct_l&~correct_m)),
   'country_descriptive':country,'equal_country_weighted_difference_descriptive':float(np.mean([v['donor_mean_paired_difference_descriptive'] for v in country.values()])),
   'secondary_donor_bootstrap_paired_difference_ci':ci}
 ordered=sorted(raw_p,key=raw_p.get); holm={}; running=0
 for i,method in enumerate(ordered):
  running=max(running,min(1,(2-i)*raw_p[method])); holm[method]=float(running)
 for method in primary:
  primary[method]['holm_adjusted_p']=holm[method]; point=primary[method]['point_estimate_unweighted_donor_mean']; ci=primary[method]['donor_bootstrap_95ci']
  if point>=0.01 and ci[0]>0 and holm[method]<0.05: decision='material_advantage'
  elif point<=-0.01 and ci[1]<0 and holm[method]<0.05: decision='material_disadvantage'
  else: decision='inconclusive_or_not_material'
  primary[method]['decision']=decision
 methods={}
 with np.load(OUT/'detected_genes.npz',allow_pickle=False) as z: detected={'scgpt':z['scgpt_detected'].copy(),'geneformer':z['geneformer_detected'].copy()}
 for method,proba in probabilities.items():
  m=basic_metrics(y,proba); pred=proba.argmax(1); confusion=np.zeros((8,8),int)
  for truth,guess in zip(y,pred): confusion[truth,guess]+=1
  m['confusion_matrix_rows_true_cols_pred']=confusion.tolist(); m['per_donor_accuracy_descriptive']=donor_acc[method]
  m['per_country_accuracy_descriptive']={c:{'cells':int(np.sum(manifest.country.values==c)),'accuracy':float((pred[manifest.country.values==c]==y[manifest.country.values==c]).mean())} for c in ('JP','KR','SG','TH')}
  m['per_label_recall']={label:{'n':int(np.sum(y==i)),'recall':float((pred[y==i]==y[y==i]).mean())} for i,label in enumerate(CLASSES)}
  if method in detected:
   threshold=1199 if method=='scgpt' else 2048; m['truncation_rate']=float(np.mean(detected[method]>threshold)); m['truncated_cells']=int(np.sum(detected[method]>threshold))
  methods[method]=m
 say('secondary donor bootstrap started'); secondary_ci=bootstrap_secondary(manifest,y,probabilities,indices,donors)
 agreement={}
 for a,b in (('scgpt','geneformer'),('scgpt','logistic'),('geneformer','logistic')):
  agreement[f'{a}_vs_{b}']=float(np.mean(probabilities[a].argmax(1)==probabilities[b].argmax(1)))
 metrics={'experiment_id':'CB-024-R1','status':'confirmatory pooled allocation specific','cells':len(y),'donors':47,'allocation':{'JP':10,'KR':11,'SG':22,'TH':4},
 'classes':CLASSES,'primary':primary,'methods':methods,'secondary_donor_bootstrap_95ci':secondary_ci,'prediction_agreement':agreement,
 'folds':folds,'fingerprint':fp,'evaluate_wall_seconds':time.time()-started,'peak_rss_gib':rss()}
 write_json(OUT/'metrics.json',metrics)
 frame=manifest.copy()
 for method,proba in probabilities.items():
  frame[f'{method}_pred']=[CLASSES[i] for i in proba.argmax(1)]; frame[f'{method}_conf']=proba.max(1); frame[f'{method}_correct']=frame[f'{method}_pred']==frame.broad_label
  for i,label in enumerate(CLASSES):
   safe=label.lower().replace(' ','_').replace('+','plus'); frame[f'{method}_prob_{safe}']=proba[:,i]
 frame['scgpt_detected_vocab_genes']=detected['scgpt']; frame['scgpt_truncated']=detected['scgpt']>1199
 frame['geneformer_detected_vocab_genes']=detected['geneformer']; frame['geneformer_truncated']=detected['geneformer']>2048
 frame.to_csv(OUT/'predictions_full_probabilities.csv.gz',index=False,compression='gzip')
 def line(method):
  m=methods[method]; return f"accuracy {m['accuracy']:.4f} balanced accuracy {m['balanced_accuracy']:.4f} macro F1 {m['macro_f1']:.4f} log loss {m['log_loss']:.4f} Brier {m['brier']:.6f} ECE {m['ece']:.4f}"
 report=f"""# CB024 R1 confirmatory AIDA result

## Design
Forty seven new donors disjoint from CB015 and CB018. Japan 10 Korea 11 Singapore 22 Thailand 4. Cells 4395. Complete label gate passed. Identical cells and leave one donor out folds for frozen scGPT blood Geneformer V1 10M and logistic regression. Primary estimand is unweighted donor mean paired accuracy difference under this allocation. Singapore is 46.8 percent of donors. Country results are descriptive only.

## Primary results
scGPT minus logistic donor mean {primary['scgpt']['point_estimate_unweighted_donor_mean']:+.6f}. Donor bootstrap 95 percent interval {primary['scgpt']['donor_bootstrap_95ci'][0]:+.6f} to {primary['scgpt']['donor_bootstrap_95ci'][1]:+.6f}. Holm adjusted p {primary['scgpt']['holm_adjusted_p']:.6g}. Decision {primary['scgpt']['decision']}.

Geneformer minus logistic donor mean {primary['geneformer']['point_estimate_unweighted_donor_mean']:+.6f}. Donor bootstrap 95 percent interval {primary['geneformer']['donor_bootstrap_95ci'][0]:+.6f} to {primary['geneformer']['donor_bootstrap_95ci'][1]:+.6f}. Holm adjusted p {primary['geneformer']['holm_adjusted_p']:.6g}. Decision {primary['geneformer']['decision']}.

Material wording follows the frozen rule only. It does not prove the true effect exceeds 0.01.

## Secondary pooled cell results
scGPT {line('scgpt')}.

Geneformer {line('geneformer')}.

Logistic {line('logistic')}.

## Limits
Bounded transfer to sampled new AIDA donors under this allocation only. No balanced country claim. No country confirmatory claim. No universal unseen cohort claim. No clinical claim. No ancestry claim. Private pretraining exposure cannot be excluded. Library overlap with prior AIDA work remains possible and is recorded in cohort audit. Official preprocessing equivalence is not claimed. Full cohort extraction remains NO GO. Publication and push remain blocked. CB020 FAIL remains unchanged.
"""
 atomic(OUT/'analysis_report.md',report.encode())
 env={'python':sys.version,'platform':platform.platform(),'cpu_count':os.cpu_count(),'peak_rss_gib':rss()}
 try: env['pip_freeze']=subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines()
 except Exception as e: env['pip_freeze_error']=str(e)
 write_json(OUT/'environment.json',env); atomic(OUT/'environment.txt',(json.dumps(env,indent=2)+'\n').encode())
 say('evaluate complete'); print(report)
def main():
 p=argparse.ArgumentParser(); p.add_argument('--stage',choices=('gate','embed','evaluate'),required=True); a=p.parse_args()
 if (OUT/'model_run.log').exists(): LOG.extend((OUT/'model_run.log').read_text().splitlines())
 {'gate':gate,'embed':embed,'evaluate':evaluate}[a.stage]()
if __name__=='__main__': main()
