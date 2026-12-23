#!/usr/bin/env python3
"""Independent CB024-R1 audit from committed artifacts and saved probabilities."""
from __future__ import annotations
import hashlib,json,math,shutil,sys,time
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'experiments/CB-024-R1-aida-confirmatory'
sys.path.insert(0,str(ROOT/'src'))
from cellboundary.data import sha256
CLASSES=['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes','FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
def close(a,b,tol=1e-10): return abs(float(a)-float(b))<=tol
def metrics(y,p):
 pred=p.argmax(1); conf=p.max(1); correct=pred==y; recalls=[]; f1=[]
 for c in range(8):
  tp=np.sum((y==c)&(pred==c)); fn=np.sum((y==c)&(pred!=c)); fp=np.sum((y!=c)&(pred==c))
  r=tp/(tp+fn); prec=tp/(tp+fp) if tp+fp else 0; recalls.append(r); f1.append(2*prec*r/(prec+r) if prec+r else 0)
 ece=0
 for b in range(10):
  mask=(conf>=b/10)&(conf<=(b+1)/10 if b==9 else conf<(b+1)/10)
  if mask.sum(): ece+=mask.mean()*abs(correct[mask].mean()-conf[mask].mean())
 return {'accuracy':float(correct.mean()),'balanced_accuracy':float(np.mean(recalls)),'macro_f1':float(np.mean(f1)),
 'log_loss':float(-np.mean(np.log(np.clip(p[np.arange(len(y)),y],1e-15,None)))),
 'brier':float(np.sum((p-np.eye(8)[y])**2)/(len(y)*8)),'ece':float(ece)}
def main():
 started=time.time(); checks={}
 manifest=pd.read_csv(OUT/'sampling_manifest.csv.gz'); dm=json.loads((OUT/'data_manifest.json').read_text()); met=json.loads((OUT/'metrics.json').read_text())
 gate=json.loads((OUT/'label_gate.json').read_text()); cohort=json.loads((OUT/'cohort_audit.json').read_text())
 with np.load(OUT/'probabilities_full.npz',allow_pickle=False) as z:
  probs={m:z[m].copy() for m in ('scgpt','geneformer','logistic')}; y=z['y_idx'].copy(); source=z['source_row'].copy()
 checks['cells_4395']=len(manifest)==4395==len(y)
 checks['donors_47']=manifest.donor_id.nunique()==47
 checks['allocation_exact']=manifest.drop_duplicates('donor_id').country.value_counts().to_dict()=={'JP':10,'KR':11,'SG':22,'TH':4}
 checks['source_identity']=np.array_equal(source,manifest.source_row.values)
 checks['labels_match_manifest']=np.array_equal(y,np.array([CLASSES.index(x) for x in manifest.broad_label]))
 checks['label_gate_complete']=gate.get('unlisted_author_labels',[])==[] and len(gate.get('observed_author_labels',[]))==35
 checks['cohort_audit_pass_limits']=cohort.get('overall_verdict')=='PASS_WITH_LIMITATIONS'
 checks['manifest_hash']=sha256(OUT/'sampling_manifest.csv.gz')==dm['sampling_manifest_sha256']
 checks['counts_hash']=sha256(ROOT/dm['selected_counts_path'])==dm['selected_counts_sha256']
 checks['probability_rows_valid']=all(np.all(np.isfinite(p)) and np.allclose(p.sum(1),1,atol=1e-6) for p in probs.values())
 # Prior donor disjointness from manifests.
 prior=set()
 for rel in ('experiments/CB-015-aida-unseen-pilot/sampling_manifest.csv.gz','experiments/CB-018-cb015-corrected-b-sensitivity/sampling_manifest.csv.gz'):
  prior |= set(pd.read_csv(ROOT/rel,usecols=['donor_id']).donor_id.astype(str))
 checks['prior_donor_disjoint']=not (set(manifest.donor_id.astype(str)) & prior)
 donor_country=manifest.drop_duplicates('donor_id').set_index('donor_id').country.to_dict()
 donors=sorted(manifest.donor_id.unique()); donor_arr=manifest.donor_id.values
 acc={m:{d:float((p.argmax(1)[donor_arr==d]==y[donor_arr==d]).mean()) for d in donors} for m,p in probs.items()}
 rng=np.random.default_rng(20261222); indices=rng.integers(0,47,size=(20000,47))
 sign_rng=np.random.default_rng(20261222); signs=sign_rng.choice(np.array([-1.,1.]),size=(100000,47))
 recomputed={}; raw={}
 for method in ('scgpt','geneformer'):
  diffs=np.array([acc[method][d]-acc['logistic'][d] for d in donors]); point=float(diffs.mean())
  boot=diffs[indices].mean(1); ci=[float(np.percentile(boot,2.5,method='linear')),float(np.percentile(boot,97.5,method='linear'))]
  p=float((1+np.sum(np.abs(signs@diffs/47)>=abs(point)))/100001); raw[method]=p
  recomputed[method]={'point':point,'ci':ci,'raw_p':p,'diffs':diffs}
 ordered=sorted(raw,key=raw.get); holm={}; running=0
 for i,m in enumerate(ordered): running=max(running,min(1,(2-i)*raw[m])); holm[m]=running
 for method in recomputed:
  saved=met['primary'][method]; r=recomputed[method]
  decision='material_advantage' if r['point']>=.01 and r['ci'][0]>0 and holm[method]<.05 else 'material_disadvantage' if r['point']<=-.01 and r['ci'][1]<0 and holm[method]<.05 else 'inconclusive_or_not_material'
  r['holm_p']=holm[method]; r['decision']=decision
  checks[f'{method}_point_recomputed']=close(r['point'],saved['point_estimate_unweighted_donor_mean'],1e-12)
  checks[f'{method}_ci_recomputed']=all(close(a,b,1e-12) for a,b in zip(r['ci'],saved['donor_bootstrap_95ci']))
  checks[f'{method}_p_recomputed']=close(r['raw_p'],saved['raw_p'],1e-12) and close(holm[method],saved['holm_adjusted_p'],1e-12)
  checks[f'{method}_decision_recomputed']=decision==saved['decision']
  checks[f'{method}_donor_diffs_recomputed']=all(close(r['diffs'][i],saved['donor_differences'][d],1e-12) for i,d in enumerate(donors))
 for method,p in probs.items():
  m=metrics(y,p)
  for k,v in m.items(): checks[f'{method}_{k}_recomputed']=close(v,met['methods'][method][k],1e-10)
 folds=met['folds']; leakage=True
 for donor,fold in folds.items():
  if donor in fold['train_donors'] or len(fold['train_donors'])!=46: leakage=False
 checks['fold_donor_leakage_absent']=leakage and len(folds)==47
 report=(OUT/'analysis_report.md').read_text()
 checks['claim_country_descriptive']='Country results are descriptive only' in report
 checks['claim_no_minimum_effect_proof']='does not prove the true effect exceeds 0.01' in report
 checks['cb020_fail_unchanged']='CB020 FAIL remains unchanged' in report
 checks['disk_floor']=shutil.disk_usage(ROOT).free>=107374182400
 verdict='PASS_WITH_LIMITATIONS' if all(checks.values()) else 'FAIL'
 limitations=['Singapore contributes 22 of 47 donors so pooled estimand is allocation specific and country results are descriptive only.',
 'Private pretraining exposure cannot be excluded.','Library overlap with prior AIDA work remains possible.',
 'Material rule does not prove true effect exceeds 0.01.','Official preprocessing equivalence is not claimed.']
 audit={'experiment_id':'CB-024-R1','verdict':verdict,'checks':checks,'failed_checks':[k for k,v in checks.items() if not v],
 'recomputed_primary':{m:{k:v for k,v in r.items() if k!='diffs'} for m,r in recomputed.items()},
 'limitations':limitations,'runtime_seconds':time.time()-started,'free_disk_bytes':shutil.disk_usage(ROOT).free}
 (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
 lines=['# CB024 R1 independent audit','',f'Verdict {verdict}.','']
 for method in ('scgpt','geneformer'):
  r=recomputed[method]; lines.append(f"{method} donor mean {r['point']:+.6f} interval {r['ci'][0]:+.6f} to {r['ci'][1]:+.6f} Holm p {r['holm_p']:.6g} decision {r['decision']}.")
 lines += ['','Failed checks '+(', '.join(audit['failed_checks']) if audit['failed_checks'] else 'none')+'.','','Limits.']+[f'- {x}' for x in limitations]
 (OUT/'audit.md').write_text('\n'.join(lines)+'\n'); print(json.dumps(audit,indent=2))
 if verdict=='FAIL': raise SystemExit(2)
if __name__=='__main__': main()
