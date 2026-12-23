#!/usr/bin/env python3
"""CB024 checkpointed embedding and evaluation within recorded resource limits."""
from __future__ import annotations
import argparse, gc, hashlib, json, os, platform, resource, shutil, subprocess, sys, tempfile, time
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo
import numpy as np, pandas as pd
from scipy import sparse
from scipy.stats import binomtest
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT/'src'))
from cellboundary.aida import fingerprint_payload, lodo_probabilities, metric_bundle
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.scgpt import collapse_to_vocab, embed_collapsed_counts, load_scgpt
OUT=ROOT/'experiments/CB-024-aida-confirmatory'; DATA=ROOT/'data/raw/cb024'; CHECK=DATA/'checkpoints'; CHUNK=256; BATCH=16; SEED=20261222

def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024/1024
def write_json(p,o): p.write_text(json.dumps(o,indent=2,default=str)+'\n')
def atomic_npz(path,**arrays):
 path.parent.mkdir(parents=True,exist_ok=True); fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=path.name+'.',suffix='.tmp')
 try:
  with os.fdopen(fd,'wb') as h: np.savez_compressed(h,**arrays); h.flush(); os.fsync(h.fileno())
  os.replace(tmp,path)
 except BaseException:
  try: os.unlink(tmp)
  except FileNotFoundError: pass
  raise

def inputs():
 manifest=pd.read_csv(OUT/'sampling_manifest.csv.gz'); dm=json.loads((OUT/'data_manifest.json').read_text())
 counts=sparse.load_npz(DATA/'selected_counts.npz').tocsr(); var=json.loads((DATA/'selected_var.json').read_text())
 checks=[(DATA/'selected_counts.npz',dm['selected_counts_sha256']),(OUT/'sampling_manifest.csv.gz',dm['sampling_manifest_sha256']),(DATA/'selected_var.json',dm['selected_var_sha256']),(OUT/'donor_selection_gate.json',dm['donor_selection_gate_sha256']),(OUT/'label_gate.json',dm['label_gate_sha256'])]
 for p,h in checks:
  if sha256(p)!=h: raise ValueError(f'hash mismatch {p}')
 if len(manifest)!=dm['selected_cells'] or manifest.donor_id.nunique()!=60: raise ValueError('manifest donor cell gate')
 if manifest.duplicated(['barcode','sample_id']).any(): raise ValueError('duplicate barcode sample')
 if set(manifest.broad_label)!=set(dm['classes']): raise ValueError('class gate')
 if counts.shape!=tuple(dm['selected_counts_shape']): raise ValueError('counts shape')
 return manifest,dm,counts,var['gene_names'],var['gene_ids']

def fingerprint(dm):
 return fingerprint_payload({'dm':dm,'preregistration_sha256':sha256(ROOT/'docs/preregistrations/cb024_aida_confirmatory.md'),'resource_limits_sha256':sha256(ROOT/'configs/compute_limits.json'),'scgpt_checkpoint_sha256':sha256(ROOT/'data/raw/cb010/best_model.pt'),'scgpt_vocab_sha256':sha256(ROOT/'data/raw/cb010/vocab.json'),'scgpt_args_sha256':sha256(ROOT/'data/raw/cb010/args.json'),'geneformer_weights_sha256':sha256(ROOT/'data/raw/cb004/Geneformer-V1-10M_model.safetensors'),'geneformer_config_sha256':sha256(ROOT/'data/raw/cb004/Geneformer-V1-10M_config.json'),'code_sha256':{n:sha256(ROOT/'src/cellboundary'/n) for n in ('scgpt.py','geneformer.py','embedding.py','aida.py','metrics.py','experiment.py')},'runner_sha256':sha256(Path(__file__)),'batch':BATCH,'chunk':CHUNK,'model_seed':20261220,'torch_threads':4,'python':sys.version})

def resource_use_path(): return OUT/'resource_use.json'
def load_resource_use():
 if resource_use_path().exists(): return json.loads(resource_use_path().read_text())
 return {'caps':json.loads((ROOT/'configs/compute_limits.json').read_text()),'timezone':'Asia/Dubai','days':{},'paid_api_usd':0,'spend_usd':0,'events':[]}
def today(): return datetime.now(ZoneInfo('Asia/Dubai')).date().isoformat()
def record(kind,seconds,note):
 led=load_resource_use(); day=led['days'].setdefault(today(),{'compute_seconds':0,'model_seconds':0,'paid_api_usd':0,'spend_usd':0})
 day['compute_seconds']+=seconds
 if kind=='heavy': day['model_seconds']+=seconds
 led['events'].append({'date_dubai':today(),'utc':datetime.now(timezone.utc).isoformat(),'kind':kind,'seconds':seconds,'note':note,'free_disk_gib':shutil.disk_usage(ROOT).free/1024**3,'peak_rss_gib':rss()})
 write_json(resource_use_path(),led); return led
def cap_check(projected_heavy=0):
 led=load_resource_use(); day=led['days'].get(today(),{'compute_seconds':0,'model_seconds':0})
 if day['compute_seconds']+projected_heavy>8*3600: raise SystemExit('resource limit stop daily compute cap')
 if day['model_seconds']+projected_heavy>4*3600: raise SystemExit('resource limit stop daily heavy model cap')
 if shutil.disk_usage(ROOT).free<100*1024**3: raise SystemExit('resource limit stop free disk below 100 GB')
 return day

def ckpt(model,a,b): return CHECK/f'{model}_{a:04d}_{b:04d}.npz'
def load_ckpt(model,a,b,fp,width):
 p=ckpt(model,a,b)
 if not p.exists(): return None
 try:
  with np.load(p,allow_pickle=False) as z:
   if str(z['fingerprint'])!=fp: return None
   emb=z['embeddings']; rows=z['row_indices']; det=z['detected']; ret=z['retained_or_token_length']; info=json.loads(str(z['info']))
   if emb.shape!=(b-a,width) or not np.array_equal(rows,np.arange(a,b)) or not np.all(np.isfinite(emb)): return None
   if det.shape!=(b-a,) or ret.shape!=(b-a,): return None
   return {'embeddings':emb.copy(),'detected':det.copy(),'retained':ret.copy(),'info':info,'cache':'hit','checkpoint_sha256':sha256(p)}
 except Exception: return None
def save_ckpt(model,a,b,fp,emb,det,ret,info):
 p=ckpt(model,a,b); atomic_npz(p,embeddings=np.asarray(emb,dtype=np.float32),row_indices=np.arange(a,b,dtype=np.int64),detected=np.asarray(det,dtype=np.int64),retained_or_token_length=np.asarray(ret,dtype=np.int64),fingerprint=np.array(fp),info=np.array(json.dumps(info,sort_keys=True,default=str))); return sha256(p)

def run_model(model,counts,gene_names,gene_ids,fp,time_limit_seconds,say):
 # time_limit_seconds is max new heavy seconds this invocation and today cap enforced chunk by chunk
 cap_check(0); started=time.perf_counter(); chunks=[]; new_seconds=0.0
 if model=='scgpt':
  import torch; torch.set_num_threads(4); t=time.perf_counter(); net,vocab,config,model_info=load_scgpt(ROOT/'data/raw/cb010'); load_s=time.perf_counter()-t
  t=time.perf_counter(); collapsed,symbols,mapping=collapse_to_vocab(counts,gene_names,vocab); collapse_s=time.perf_counter()-t; width=512
 else:
  t=time.perf_counter(); net=load_geneformer(); load_s=time.perf_counter()-t
  token_dict,median_dict,mapping_dict=load_dictionaries(ROOT/'data/raw/cb004')
  t=time.perf_counter(); collapsed,kept,mapping=collapse_columns(counts,gene_ids,token_dict,mapping_dict); collapse_s=time.perf_counter()-t; width=256
  totals=np.asarray(counts.sum(1)).ravel()
 # preprocessing counts toward compute but not heavy inference. Record once per invocation.
 record('compute',load_s+collapse_s,f'{model} load and collapse')
 for a in range(0,counts.shape[0],CHUNK):
  b=min(a+CHUNK,counts.shape[0]); cached=load_ckpt(model,a,b,fp,width)
  if cached: chunks.append(cached); say(f'{model} checkpoint hit {a} {b}'); continue
  # estimate from completed new chunks or planning rate
  rate={'scgpt':2.216,'geneformer':0.596}[model]
  done=[c for c in chunks if c['cache']=='miss']
  if done: rate=sum(c['info']['chunk_elapsed_seconds'] for c in done)/sum(len(c['embeddings']) for c in done)
  projected=rate*(b-a)*1.15
  if new_seconds+projected>time_limit_seconds:
   say(f'{model} resource limit stop before chunk {a} projected {projected:.1f}s new {new_seconds:.1f}s limit {time_limit_seconds:.1f}s')
   return {'complete':False,'chunks':chunks,'new_model_seconds':new_seconds,'next_start':a,'model_info':model_info if model=='scgpt' else {},'mapping_info':mapping,'load_seconds':load_s,'collapse_seconds':collapse_s}
  cap_check(projected)
  t=time.perf_counter()
  if model=='scgpt':
   emb,info,det,ret=embed_collapsed_counts(collapsed[a:b],symbols,net,vocab,config,batch_size=BATCH,max_length=1200,seed=20261220,row_indices=np.arange(a,b),log=lambda m:say(f'scgpt {a} {m}'))
  else:
   seqs,tok=tokenize_cells(collapsed[a:b],totals[a:b],kept,token_dict,median_dict)
   if any(len(s)==0 for s in seqs): raise ValueError('empty Geneformer sequence')
   emb,inf_s=embed_sequences(net,seqs,batch_size=BATCH,log=lambda m:say(f'geneformer {a} {m}'))
   det=np.diff(collapsed[a:b].indptr).astype(np.int64); ret=np.array([len(s) for s in seqs],dtype=np.int64); info={'tokenization':tok,'inference_seconds':inf_s}
  elapsed=time.perf_counter()-t; new_seconds+=elapsed
  info={**info,'chunk_elapsed_seconds':elapsed,'peak_rss_gib_after':rss(),'date_dubai':today()}
  digest=save_ckpt(model,a,b,fp,emb,det,ret,info); record('heavy',elapsed,f'{model} chunk {a} {b}')
  chunks.append({'embeddings':emb,'detected':det,'retained':ret,'info':info,'cache':'miss','checkpoint_sha256':digest})
  say(f'{model} checkpoint saved {a} {b} {elapsed:.1f}s rss {rss():.3f} GiB')
  if rss()>4: raise ValueError('peak RSS above 4 GiB')
 result={'complete':True,'embeddings':np.vstack([c['embeddings'] for c in chunks]),'detected':np.concatenate([c['detected'] for c in chunks]),'retained':np.concatenate([c['retained'] for c in chunks]),'chunks':[{'cache':c['cache'],'checkpoint_sha256':c['checkpoint_sha256'],'info':c['info']} for c in chunks],'new_model_seconds':new_seconds,'wall_seconds':time.perf_counter()-started,'model_info':model_info if model=='scgpt' else {},'mapping_info':mapping,'load_seconds':load_s,'collapse_seconds':collapse_s,'peak_rss_gib':rss()}
 del net,collapsed; gc.collect(); return result

def primary(y,first,second,donors):
 donors=np.asarray(donors).astype(str); dl=sorted(set(donors)); f=first.argmax(1)==y; s=second.argmax(1)==y
 fc=np.array([f[donors==d].sum() for d in dl],float); sc=np.array([s[donors==d].sum() for d in dl],float); tot=np.array([(donors==d).sum() for d in dl],float)
 rng=np.random.default_rng(SEED); draws=rng.integers(0,len(dl),size=(20000,len(dl))); diffs=(fc[draws].sum(1)-sc[draws].sum(1))/tot[draws].sum(1)
 # donor sign flip on donor accuracy differences weighted by donor cells to match pooled point. Exact enumeration impossible 2^60. Use 200000 Monte Carlo with seed plus observed.
 donor_diff=(fc-sc)/tot; weights=tot/tot.sum(); obs=float(np.sum(weights*donor_diff)); signs=rng.choice([-1,1],size=(200000,len(dl))); null=signs@(weights*donor_diff); p=float((np.sum(np.abs(null)>=abs(obs))+1)/(len(null)+1))
 point=float(f.mean()-s.mean()); ci=[float(np.percentile(diffs,2.5)),float(np.percentile(diffs,97.5))]
 b=int((f&~s).sum()); c=int((s&~f).sum())
 return {'accuracy_diff_first_minus_second':point,'donor_bootstrap_95ci_diff':ci,'donor_bootstrap_resamples':20000,'donor_bootstrap_seed':SEED,'sign_flip_permutations':200000,'sign_flip_seed':SEED,'sign_flip_two_sided_p':p,'mcnemar_discordant_first_only_correct':b,'mcnemar_discordant_second_only_correct':c,'mcnemar_binomial_p':float(binomtest(min(b,c),b+c,0.5).pvalue) if b+c else 1.0}
def holm(pvals):
 order=np.argsort(pvals); adj=np.empty(len(pvals)); running=0
 for rank,idx in enumerate(order): running=max(running,(len(pvals)-rank)*pvals[idx]); adj[idx]=min(1,running)
 return adj.tolist()

def evaluate(manifest,dm,counts,scgpt,geneformer,fp,say):
 classes=dm['classes']; y=np.array([classes.index(x) for x in manifest.broad_label]); t=time.perf_counter()
 probabilities,folds=lodo_probabilities({'scgpt':scgpt['embeddings'],'geneformer':geneformer['embeddings']},counts,y,manifest.donor_id.values,len(classes))
 head_s=time.perf_counter()-t; record('compute',head_s,'LODO heads and logistic')
 metrics=metric_bundle(manifest,classes,probabilities)
 # replace paired with prereg primary
 prim={}
 for method in ('scgpt','geneformer'): prim[f'{method}_minus_logistic']=primary(y,probabilities[method],probabilities['logistic'],manifest.donor_id.values)
 adj=holm([prim['scgpt_minus_logistic']['sign_flip_two_sided_p'],prim['geneformer_minus_logistic']['sign_flip_two_sided_p']])
 for key,p in zip(['scgpt_minus_logistic','geneformer_minus_logistic'],adj):
  r=prim[key]; r['holm_adjusted_p']=float(p)
  if r['accuracy_diff_first_minus_second']>=0.01 and r['donor_bootstrap_95ci_diff'][0]>0 and p<0.05: r['decision']='material_advantage'
  elif r['accuracy_diff_first_minus_second']<=-0.01 and r['donor_bootstrap_95ci_diff'][1]<0 and p<0.05: r['decision']='material_disadvantage'
  else: r['decision']='inconclusive_or_not_material'
 metrics['paired']=prim; metrics['primary_endpoints']=prim; metrics['head_and_baseline_wall_seconds']=head_s; metrics['folds']=folds; metrics['selected_cells']=int(len(manifest)); metrics['donors']=60; metrics['classes']=classes
 metrics['truncation']={'scgpt_cells':int(np.sum(scgpt['detected']>1199)),'geneformer_cells':int(np.sum(geneformer['detected']>2048))}
 write_json(OUT/'metrics.json',metrics)
 atomic_npz(OUT/'embeddings.npz',scgpt=scgpt['embeddings'],geneformer=geneformer['embeddings'],selected_row_index=np.arange(len(manifest)),fingerprint=np.array(fp))
 atomic_npz(OUT/'probabilities_full.npz',**probabilities,y_idx=y,classes=np.array(classes),selected_row_index=np.arange(len(manifest)),fingerprint=np.array(fp))
 frame=manifest.copy(); frame['scgpt_detected_vocab_genes']=scgpt['detected']; frame['scgpt_retained_genes']=scgpt['retained']; frame['scgpt_truncated']=scgpt['detected']>1199; frame['geneformer_detected_vocab_genes']=geneformer['detected']; frame['geneformer_token_length']=geneformer['retained']; frame['geneformer_truncated']=geneformer['detected']>2048
 for method,proba in probabilities.items():
  frame[f'{method}_pred']=[classes[i] for i in proba.argmax(1)]; frame[f'{method}_conf']=proba.max(1); frame[f'{method}_correct']=frame[f'{method}_pred']==frame.broad_label
  for i,label in enumerate(classes): frame[f"{method}_prob_{label.lower().replace(' ','_').replace('+','plus')}"]=proba[:,i]
 frame.to_csv(OUT/'predictions_full_probabilities.csv.gz',index=False,compression='gzip')
 return metrics

def manifests(manifest,dm,scgpt,geneformer,metrics,fp):
 model={'scgpt':{'repo':'perturblab/scgpt-blood','revision':'f750d986','licence':'MIT','checkpoint_sha256':sha256(ROOT/'data/raw/cb010/best_model.pt'),'vocab_sha256':sha256(ROOT/'data/raw/cb010/vocab.json'),'pooling':'CLS L2 normalized','preprocessing':'CB010 frozen pipeline seed 20261220 plus selected row index','mapping_info':scgpt['mapping_info'],'model_info':scgpt['model_info'],'detected_vocab_genes':{'min':int(scgpt['detected'].min()),'median':float(np.median(scgpt['detected'])),'max':int(scgpt['detected'].max()),'truncated_cells':int(np.sum(scgpt['detected']>1199))}},'geneformer':{'repo':'ctheodoris/Geneformer','revision':'1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5','subfolder':'Geneformer-V1-10M','licence':'Apache-2.0','weights_sha256':sha256(ROOT/'data/raw/cb004/Geneformer-V1-10M_model.safetensors'),'pooling':'mean non pad last hidden','preprocessing':'CB004 frozen V1 rank value tokenization truncation 2048','collapse_stats':geneformer['mapping_info'],'token_lengths':{'min':int(geneformer['retained'].min()),'median':float(np.median(geneformer['retained'])),'max':int(geneformer['retained'].max()),'truncated_cells':int(np.sum(geneformer['detected']>2048))}},'fingerprint':fp,'checkpoint_chunks':{'scgpt':scgpt['chunks'],'geneformer':geneformer['chunks']},'resource_use':load_resource_use()}
 write_json(OUT/'model_manifest.json',model)
 write_json(OUT/'experiment_metadata.json',{'experiment_id':'CB-024','title':'Confirmatory AIDA new donor study','preregistration_sha256':sha256(ROOT/'docs/preregistrations/cb024_aida_confirmatory.md'),'selected_cells':int(len(manifest)),'donors':60,'classes':dm['classes'],'full_cohort_extraction':'NO_GO','scope':'bounded pilot','john_approval':'2026-12-22'})
 env={'python':sys.version,'platform':platform.platform(),'cpu_count':os.cpu_count(),'peak_rss_gib':rss()}
 try: env['pip_freeze']=subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines()
 except Exception as e: env['pip_freeze_error']=str(e)
 write_json(OUT/'environment.json',env); (OUT/'environment.txt').write_text(json.dumps(env,indent=2)+'\n')
 def line(m):
  x=metrics['methods'][m]; return f"accuracy {x['accuracy']:.4f} balanced accuracy {x['balanced_accuracy']:.4f} macro F1 {x['macro_f1']:.4f} log loss {x['log_loss']:.4f} Brier {x['brier']:.4f} ECE {x['ece']:.4f}"
 p=metrics['paired']
 report=f"""# CB024 confirmatory AIDA new donor study

## Design
Preregistration was frozen before execution. Sixty new healthy donors were disjoint from CB015 and CB018. Allocation was Japan 18 Korea 18 Singapore 16 Thailand 8. Complete label gate passed before sampling. Cap was 12 cells per donor class. Selected cells {len(manifest)}. Identical cells and leave one donor out folds served scGPT Geneformer and logistic. Full probabilities are saved.

## Results
scGPT {line('scgpt')}.

Geneformer {line('geneformer')}.

Logistic {line('logistic')}.

Paired scGPT minus logistic {p['scgpt_minus_logistic']['accuracy_diff_first_minus_second']:+.4f} interval {p['scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to {p['scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f} Holm p {p['scgpt_minus_logistic']['holm_adjusted_p']:.4g} decision {p['scgpt_minus_logistic']['decision']}.

Paired Geneformer minus logistic {p['geneformer_minus_logistic']['accuracy_diff_first_minus_second']:+.4f} interval {p['geneformer_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to {p['geneformer_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f} Holm p {p['geneformer_minus_logistic']['holm_adjusted_p']:.4g} decision {p['geneformer_minus_logistic']['decision']}.

Secondary endpoints are descriptive in metrics.json.

## Claim boundary
Result supports bounded transfer to sampled new AIDA donors under this protocol only. It does not prove universal unseen cohort generalization clinical utility ancestry generalization official preprocessing equivalence or absence of private pretraining exposure. Full cohort extraction remains NO GO. Claims remain bounded to this protocol.
"""
 (OUT/'analysis_report.md').write_text(report)
 (OUT/'limitations.md').write_text('# CB024 limitations\n\nPrivate pretraining sharing cannot be excluded. Author labels and country site batch age sex population depth and detected genes remain confounders. India is outside scope. Frozen embeddings and linear heads were tested. Official preprocessing equivalence is not claimed. Full cohort extraction remains NO GO.\n')

def main():
 ap=argparse.ArgumentParser(); ap.add_argument('--stage',choices=('scgpt','geneformer','evaluate','status'),required=True); ap.add_argument('--time-limit-seconds',type=float,default=0); args=ap.parse_args()
 OUT.mkdir(parents=True,exist_ok=True); CHECK.mkdir(parents=True,exist_ok=True)
 log=[]
 def say(m):
  line=f"{datetime.now(timezone.utc).isoformat()} {m}"; print(line,flush=True); log.append(line); (OUT/'run.log').write_text('\n'.join(log)+'\n')
 manifest,dm,counts,gene_names,gene_ids=inputs(); fp=fingerprint(dm); say(f'CB024 {args.stage} cells {len(manifest)} fingerprint {fp}')
 if args.stage in ('scgpt','geneformer'):
  if args.time_limit_seconds<=0: raise SystemExit('time limit seconds required')
  result=run_model(args.stage,counts,gene_names,gene_ids,fp,args.time_limit_seconds,say)
  say(f"{args.stage} complete {result['complete']} new_model_seconds {result['new_model_seconds']:.1f}")
  print(json.dumps({'complete':result['complete'],'new_model_seconds':result['new_model_seconds'],'next_start':result.get('next_start'),'resource_use':load_resource_use()['days']},indent=2)); return
 if args.stage=='status':
  print(json.dumps({'cells':len(manifest),'fingerprint':fp,'resource_use':load_resource_use()},indent=2)); return
 # evaluate requires both complete from checkpoints. Run with zero time limit returns complete only if all cached.
 scgpt=run_model('scgpt',counts,gene_names,gene_ids,fp,0.001,say); geneformer=run_model('geneformer',counts,gene_names,gene_ids,fp,0.001,say)
 if not scgpt['complete'] or not geneformer['complete']: raise SystemExit('embeddings incomplete evaluation blocked')
 metrics=evaluate(manifest,dm,counts,scgpt,geneformer,fp,say); manifests(manifest,dm,scgpt,geneformer,metrics,fp); say('CB024 evaluation complete')
 print(json.dumps({'methods':{m:{k:metrics['methods'][m][k] for k in ('accuracy','balanced_accuracy','macro_f1','log_loss','brier','ece')} for m in metrics['methods']},'paired':metrics['paired'],'resource_use':load_resource_use()['days']},indent=2))
if __name__=='__main__': main()
