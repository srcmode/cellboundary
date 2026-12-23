#!/usr/bin/env python3
"""Runtime study repeated runtime, scaling, and reproducibility benchmark.

Real Wilk CB010 pilot cells only. Nested 12, 24, 48 cell subsets evenly
spaced by detected raw gene count. The 24 cell subset is repeated three
times per model. No historical artifact is modified.
"""
from __future__ import annotations
import csv, hashlib, json, os, platform, resource, statistics, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.scgpt import embed_counts, load_scgpt
from cellboundary.wilk import load_wilk_healthy
OUT=ROOT/'experiments/CB-014-runtime-reproducibility';SEED=20261220;BATCH=16

def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024/1024
def timed(fn):
 w=time.perf_counter();c=time.process_time();r=fn();return r,{'wall_seconds':time.perf_counter()-w,'cpu_seconds':time.process_time()-c,'peak_rss_gib_after':rss()}
def pilot_indices(y,donors,cap=50):
 rng=np.random.default_rng(SEED);chosen=[]
 for donor in sorted(set(donors)):
  for label in sorted(set(y)):
   idx=np.where((donors==donor)&(y==label))[0]
   if len(idx)>cap:idx=np.sort(rng.choice(idx,size=cap,replace=False))
   chosen.extend(idx.tolist())
 return np.sort(np.array(chosen))
def embeddings_hash(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def compare(a,b):
 cos=np.sum(a*b,axis=1)/(np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1))
 return {'hash_equal':embeddings_hash(a)==embeddings_hash(b),'max_abs_diff':float(np.max(np.abs(a-b))),'median_cosine':float(np.median(cos)),'min_cosine':float(np.min(cos))}

def main():
 OUT.mkdir(parents=True,exist_ok=True);started=datetime.now(timezone.utc);rows=[];log=[]
 def say(m):print(m,flush=True);log.append(f"{datetime.now(timezone.utc).isoformat()} {m}")
 say('CB014 Runtime reproducibility started')
 (X,y,meta,gene_names,gene_ids,manifest),load_timing=timed(lambda:load_wilk_healthy(ROOT/'data/raw/cb003'))
 donors=meta['donor'].values.astype(str);pilot=pilot_indices(y,donors);pm=meta.iloc[pilot].reset_index(drop=True)
 order=np.argsort(pm['n_genes_raw'].values,kind='stable')
 pos48=np.sort(order[np.unique(np.linspace(0,len(order)-1,48).round().astype(int))])
 # Nested representative subsets from gene-count sorted 48.
 sorted48=pos48[np.argsort(pm.iloc[pos48]['n_genes_raw'].values,kind='stable')]
 subsets={12:np.sort(sorted48[::4]),24:np.sort(sorted48[::2]),48:np.sort(sorted48)}
 say(f"nested subsets 12 24 48 from real Wilk pilot; data load {load_timing['wall_seconds']:.2f}s")
 results={'data_load':load_timing,'subsets':{str(k):{'cells':len(v),'barcodes_sha256':hashlib.sha256('\n'.join(pm.iloc[v].barcode.astype(str)).encode()).hexdigest(),'n_genes_median':float(pm.iloc[v].n_genes_raw.median()),'n_genes_min':int(pm.iloc[v].n_genes_raw.min()),'n_genes_max':int(pm.iloc[v].n_genes_raw.max())} for k,v in subsets.items()},'runs':[]}
 embeddings={}
 # scGPT
 (model,vocab,config,info),mt=timed(lambda:load_scgpt(ROOT/'data/raw/cb010'));results['scgpt_model_load']=mt
 plan=[(12,1),(24,1),(24,2),(24,3),(48,1)]
 for n,rep in plan:
  pos=subsets[n];idx=pilot[pos]
  (emb,inf),t=timed(lambda idx=idx:embed_counts(X[idx],gene_names,model,vocab,config,batch_size=BATCH,max_length=1200,seed=SEED))
  key=f'scgpt_{n}_rep{rep}';embeddings[key]=emb
  row={'model':'scgpt','stage':'preprocess_plus_inference','cells':n,'repeat':rep,**t,'seconds_per_cell':t['wall_seconds']/n,'cells_per_second':n/t['wall_seconds'],'embedding_sha256':embeddings_hash(emb),'truncated_cells':inf['cells_sampled_to_max_length']}
  rows.append(row);results['runs'].append(row);say(f"scGPT {n} rep{rep} {t['wall_seconds']:.2f}s {row['seconds_per_cell']:.3f}s/cell")
 del model
 # Geneformer with separate tokenization stage
 gf,mt=timed(load_geneformer);results['geneformer_model_load']=mt
 token_dict,median_dict,mapping_dict=load_dictionaries(ROOT/'data/raw/cb004')
 for n,rep in plan:
  pos=subsets[n];idx=pilot[pos]
  def prep(idx=idx):
   collapsed,kept,collapse=collapse_columns(X[idx],gene_ids,token_dict,mapping_dict)
   totals=np.asarray(X[idx].sum(1)).ravel();seqs,tok=tokenize_cells(collapsed,totals,kept,token_dict,median_dict);return seqs,tok
  (seqs,tok),pt=timed(prep)
  (emb,secs),t=timed(lambda seqs=seqs:embed_sequences(gf,seqs,batch_size=BATCH,log=lambda _:None))
  key=f'geneformer_{n}_rep{rep}';embeddings[key]=emb
  prow={'model':'geneformer','stage':'collapse_plus_tokenization','cells':n,'repeat':rep,**pt,'seconds_per_cell':pt['wall_seconds']/n,'cells_per_second':n/pt['wall_seconds'],'embedding_sha256':'','truncated_cells':tok['truncated_cells']}
  row={'model':'geneformer','stage':'inference','cells':n,'repeat':rep,**t,'seconds_per_cell':t['wall_seconds']/n,'cells_per_second':n/t['wall_seconds'],'embedding_sha256':embeddings_hash(emb),'truncated_cells':tok['truncated_cells']}
  rows.extend([prow,row]);results['runs'].extend([prow,row]);say(f"Geneformer {n} rep{rep} prep {pt['wall_seconds']:.2f}s inference {t['wall_seconds']:.2f}s")
 del gf
 # Serialization timing
 def serialize():np.savez_compressed(OUT/'runtime_embeddings.npz',**embeddings)
 _,st=timed(serialize);results['serialization']=st
 results['reproducibility']={}
 for model_name in ('scgpt','geneformer'):
  base=embeddings[f'{model_name}_24_rep1']
  results['reproducibility'][model_name]={'rep2_vs_rep1':compare(base,embeddings[f'{model_name}_24_rep2']),'rep3_vs_rep1':compare(base,embeddings[f'{model_name}_24_rep3'])}
 results['repeat_summary']={}
 for model_name,stage in (('scgpt','preprocess_plus_inference'),('geneformer','inference')):
  vals=[r['seconds_per_cell'] for r in rows if r['model']==model_name and r['stage']==stage and r['cells']==24]
  results['repeat_summary'][model_name]={'seconds_per_cell_values':vals,'median':statistics.median(vals),'mean':statistics.mean(vals),'stdev':statistics.stdev(vals) if len(vals)>1 else 0.0,'coefficient_of_variation':(statistics.stdev(vals)/statistics.mean(vals) if len(vals)>1 else 0.0)}
 results['scaling']={}
 for model_name,stage in (('scgpt','preprocess_plus_inference'),('geneformer','inference')):
  vals={}
  for n in (12,24,48):
   candidates=[r['seconds_per_cell'] for r in rows if r['model']==model_name and r['stage']==stage and r['cells']==n]
   vals[str(n)]=statistics.median(candidates)
  results['scaling'][model_name]=vals
 cpu_model='unknown'
 try:
  for line in Path('/proc/cpuinfo').read_text().splitlines():
   if line.startswith('model name'):cpu_model=line.split(':',1)[1].strip();break
 except Exception:pass
 mem_total=None
 try:
  for line in Path('/proc/meminfo').read_text().splitlines():
   if line.startswith('MemTotal'):mem_total=int(line.split()[1])/1024/1024
 except Exception:pass
 results['environment']={'platform':platform.platform(),'python':sys.version,'cpu_model':cpu_model,'cpu_count':os.cpu_count(),'memory_total_gib':mem_total,'peak_rss_gib_process':rss(),'batch_size':BATCH,'seed':SEED,'thread_env':{k:os.environ.get(k) for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS')}}
 try:results['environment']['pip_freeze']=subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines()
 except Exception as e:results['environment']['pip_freeze_error']=str(e)
 results['limitations']=['Wilk cells only. AIDA mean genes per cell 2011 from CELLxGENE API, so Geneformer token length and scGPT truncation may differ materially.','scGPT preprocessing and inference are combined in embed_counts. Geneformer collapse tokenization and inference are separate.','Other machine work may affect wall time. CPU time and repeats quantify variability but do not isolate contention.','No AIDA download or performance inspection.']
 (OUT/'runtime_profile.json').write_text(json.dumps(results,indent=2)+'\n')
 with open(OUT/'runtime_measurements.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0].keys()));w.writeheader();w.writerows(rows)
 (OUT/'runtime_manifest.json').write_text(json.dumps({'experiment_id':'CB-014','study':'Runtime study','started_utc':started.isoformat(),'finished_utc':datetime.now(timezone.utc).isoformat(),'real_cells_max_subset':48,'nested_subsets':[12,24,48],'repeats_24_cells':3,'historical_artifacts_modified':False},indent=2)+'\n')
 (OUT/'runtime_environment.json').write_text(json.dumps(results['environment'],indent=2)+'\n')
 (OUT/'dataset_manifest.json').write_text(json.dumps({'source':'Wilk GSE150728 healthy CB010 pilot real cells','subsets':results['subsets']},indent=2)+'\n')
 (OUT/'model_manifest.json').write_text(json.dumps({'scgpt_checkpoint_sha256':sha256(ROOT/'data/raw/cb010/best_model.pt'),'geneformer_weights_sha256':sha256(ROOT/'data/raw/cb004/Geneformer-V1-10M_model.safetensors')},indent=2)+'\n')
 (OUT/'experiment_metadata.json').write_text(json.dumps({'experiment_id':'CB-014','title':'Runtime scaling reproducibility','full_cohort_extraction':'NO_GO'},indent=2)+'\n')
 (OUT/'metrics.json').write_text(json.dumps({'repeat_summary':results['repeat_summary'],'scaling_seconds_per_cell':results['scaling'],'reproducibility':results['reproducibility'],'peak_rss_gib':rss()},indent=2)+'\n')
 (OUT/'environment.txt').write_text(json.dumps(results['environment'],indent=2)+'\n')
 sc=results['repeat_summary']['scgpt'];gfres=results['repeat_summary']['geneformer']
 report=f"""# CB014 Runtime scaling and reproducibility\n\nReal Wilk CB010 pilot cells. Nested subsets 12, 24, 48 evenly spaced by detected raw genes. Twenty four cell subset repeated three times per model. Batch size 16. CPU only.\n\nscGPT preprocess plus inference median {sc['median']:.3f} seconds per cell across repeats. Coefficient of variation {sc['coefficient_of_variation']:.3f}. Scaling seconds per cell {results['scaling']['scgpt']}.\n\nGeneformer inference median {gfres['median']:.3f} seconds per cell across repeats. Coefficient of variation {gfres['coefficient_of_variation']:.3f}. Scaling seconds per cell {results['scaling']['geneformer']}. Collapse and tokenization measured separately in CSV.\n\nPeak process RSS {rss():.3f} GiB. Reproducibility comparisons are in metrics JSON. Hash equality, maximum absolute difference, and cosine are reported separately. Similar embeddings are not called identical unless hash equal.\n\nAIDA mean genes per cell is 2011 from primary CELLxGENE API. Wilk benchmark therefore does not directly estimate AIDA Geneformer tokenization or inference, and scGPT truncation rate will be higher. Frozen protocol first 256 cell runtime gate remains required after approved download.\n\nNo historical artifact modified. No AIDA download. Full cohort extraction NO GO.\n"""
 (OUT/'analysis_report.md').write_text(report);(OUT/'runtime_scaling_analysis.md').write_text(report);(OUT/'runtime_reproducibility_report.md').write_text(report)
 say('CB014 complete');(OUT/'run.log').write_text('\n'.join(log)+'\n')
 print(json.dumps({'repeat_summary':results['repeat_summary'],'scaling':results['scaling'],'reproducibility':results['reproducibility'],'peak_rss_gib':rss()},indent=2))
if __name__=='__main__':main()
