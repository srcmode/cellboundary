#!/usr/bin/env python3
"""Independent CB024 audit from committed artifacts only."""
from __future__ import annotations
import hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT/'src'))
from cellboundary.data import sha256
OUT=ROOT/'experiments/CB-024-aida-confirmatory'; DATA=ROOT/'data/raw/cb024'; SEED=20261222

def primary(y,first,second,donors):
 donors=np.asarray(donors).astype(str); dl=sorted(set(donors)); f=first.argmax(1)==y; s=second.argmax(1)==y
 fc=np.array([f[donors==d].sum() for d in dl],float); sc=np.array([s[donors==d].sum() for d in dl],float); tot=np.array([(donors==d).sum() for d in dl],float)
 rng=np.random.default_rng(SEED); draws=rng.integers(0,len(dl),size=(20000,len(dl))); diffs=(fc[draws].sum(1)-sc[draws].sum(1))/tot[draws].sum(1)
 donor_diff=(fc-sc)/tot; weights=tot/tot.sum(); obs=float(np.sum(weights*donor_diff)); signs=rng.choice([-1,1],size=(200000,len(dl))); null=signs@(weights*donor_diff); p=float((np.sum(np.abs(null)>=abs(obs))+1)/(len(null)+1))
 return float(f.mean()-s.mean()),[float(np.percentile(diffs,2.5)),float(np.percentile(diffs,97.5))],p,int((f&~s).sum()),int((s&~f).sum())
def holm(pvals):
 order=np.argsort(pvals); adj=np.empty(len(pvals)); run=0
 for rank,idx in enumerate(order): run=max(run,(len(pvals)-rank)*pvals[idx]); adj[idx]=min(1,run)
 return adj.tolist()

def main():
 checks={}; manifest=pd.read_csv(OUT/'sampling_manifest.csv.gz'); dm=json.loads((OUT/'data_manifest.json').read_text()); gate=json.loads((OUT/'donor_selection_gate.json').read_text()); label=json.loads((OUT/'label_gate.json').read_text()); metrics=json.loads((OUT/'metrics.json').read_text()); resource_use=json.loads((OUT/'resource_use.json').read_text())
 prior=set()
 for p in [ROOT/'experiments/CB-015-aida-unseen-pilot/sampling_manifest.csv.gz',ROOT/'experiments/CB-018-cb015-corrected-b-sensitivity/sampling_manifest.csv.gz']: prior.update(pd.read_csv(p,usecols=['donor_id']).donor_id.astype(str))
 checks['preregistration_hash']=sha256(ROOT/'docs/preregistrations/cb024_aida_confirmatory.md')==gate['registered_preregistration_sha256']
 checks['asset_hash_recorded']=dm['asset_sha256']=='9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e'
 checks['label_gate_complete']=label['unlisted']==[] and set(label['observed_author_labels'])<=set(label['mapped'])|set(label['excluded'])
 checks['class_gate']=all(v['pass'] for v in gate['class_gate'].values())
 checks['sixty_new_donors']=manifest.donor_id.nunique()==60 and not (set(manifest.donor_id)&prior)
 checks['allocation']=manifest.groupby('country').donor_id.nunique().to_dict()=={'JP':18,'KR':18,'SG':16,'TH':8}
 checks['cap_12']=manifest.groupby(['donor_id','broad_label']).size().max()<=12
 checks['each_donor_each_class_at_least_5_selected_or_available_gate']=all(all(v>=5 for v in r['label_counts'].values()) for r in gate['selected_summary'])
 checks['library_disjoint']=manifest.groupby('library_id').donor_id.nunique().max()==1
 checks['sample_disjoint']=manifest.groupby('sample_id').donor_id.nunique().max()==1
 checks['duplicate_barcode_sample']=not manifest.duplicated(['barcode','sample_id']).any()
 checks['manifest_hash']=sha256(OUT/'sampling_manifest.csv.gz')==dm['sampling_manifest_sha256']
 checks['counts_hash']=sha256(DATA/'selected_counts.npz')==dm['selected_counts_sha256']
 checks['resource_limits']=all(v['compute_seconds']<=8*3600 and v['model_seconds']<=4*3600 and v['paid_api_usd']<=5 for v in resource_use['days'].values())
 checks['no_spend']=resource_use.get('spend_usd',0)==0 and resource_use.get('paid_api_usd',0)==0
 with np.load(OUT/'probabilities_full.npz',allow_pickle=False) as z:
  y=z['y_idx']; classes=list(z['classes']); probs={m:z[m].copy() for m in ('scgpt','geneformer','logistic')}
 checks['classes']=classes==dm['classes']
 checks['probability_rows']=all(np.all(np.isfinite(p)) and np.allclose(p.sum(1),1,atol=1e-6) for p in probs.values())
 recomputed={}
 for m in probs: recomputed[m]={'accuracy':float((probs[m].argmax(1)==y).mean()),'correct':int((probs[m].argmax(1)==y).sum())}
 checks['accuracy_recomputed']=all(abs(recomputed[m]['accuracy']-metrics['methods'][m]['accuracy'])<1e-12 for m in probs)
 prim={}; pvals=[]
 for m in ('scgpt','geneformer'):
  point,ci,p,b,c=primary(y,probs[m],probs['logistic'],manifest.donor_id.values); prim[m]={'point':point,'ci':ci,'p':p,'discordant':[b,c]}; pvals.append(p)
 adj=holm(pvals)
 for m,a in zip(('scgpt','geneformer'),adj):
  prim[m]['holm']=a; saved=metrics['paired'][f'{m}_minus_logistic']
  prim[m]['decision']='material_advantage' if prim[m]['point']>=0.01 and prim[m]['ci'][0]>0 and a<0.05 else 'material_disadvantage' if prim[m]['point']<=-0.01 and prim[m]['ci'][1]<0 and a<0.05 else 'inconclusive_or_not_material'
  checks[f'{m}_primary_recomputed']=abs(prim[m]['point']-saved['accuracy_diff_first_minus_second'])<1e-12 and np.allclose(prim[m]['ci'],saved['donor_bootstrap_95ci_diff'],atol=1e-12) and abs(prim[m]['p']-saved['sign_flip_two_sided_p'])<1e-12 and abs(a-saved['holm_adjusted_p'])<1e-12 and prim[m]['decision']==saved['decision']
 checks['folds_60']=len(metrics['folds'])==60 and all(d not in v['train_donors'] for d,v in metrics['folds'].items())
 verdict='PASS' if all(checks.values()) else 'FAIL'
 audit={'experiment_id':'CB-024','verdict':verdict,'checks':checks,'recomputed':recomputed,'primary_recomputed':prim,'resource_use_days':resource_use['days'],'limitations':['Private pretraining sharing cannot be excluded','India outside scope','Frozen embeddings linear heads','Official preprocessing equivalence not claimed','Full cohort extraction NO GO']}
 (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
 lines=['# CB024 independent audit','',f'Verdict {verdict}.','']
 for k,v in checks.items(): lines.append(f'{k} {str(v).lower()}.')
 lines += ['',f"Logistic accuracy {recomputed['logistic']['accuracy']:.4f}.",f"scGPT accuracy {recomputed['scgpt']['accuracy']:.4f}.",f"Geneformer accuracy {recomputed['geneformer']['accuracy']:.4f}.",f"scGPT minus logistic {prim['scgpt']['point']:+.4f} decision {prim['scgpt']['decision']}.",f"Geneformer minus logistic {prim['geneformer']['point']:+.4f} decision {prim['geneformer']['decision']}.",'','Claim stays bounded to sampled new AIDA donors under preregistered protocol. Full cohort extraction remains NO GO.']
 (OUT/'audit.md').write_text('\n'.join(lines)+'\n')
 print(json.dumps(audit,indent=2))
if __name__=='__main__': main()
