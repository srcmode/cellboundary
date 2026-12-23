#!/usr/bin/env python3
"""CB024 R1 feasibility and planning power. No donor selection or sampling."""
from __future__ import annotations
import json, sys, time
from collections import Counter
from pathlib import Path
import h5py, numpy as np, pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT/'src'))
from cellboundary.aida import read_h5_column
OUT=ROOT/'experiments/CB-024-R1-aida-confirmatory'
ASSET=ROOT/'data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad'
CLASSES=['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes','FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
MAP={'naive_B':'B cells','memory_B_unknown':'B cells','atypical_B':'B cells','B_unknown':'B cells','memory_B_IGHMhi':'B cells','memory_B_IGHMlo':'B cells','CD4+_T_naive':'CD4 T cells','CD4+_T_cm':'CD4 T cells','CD4+_T_em':'CD4 T cells','Treg':'CD4 T cells','CD4+_T_cyt':'CD4 T cells','CD4+_T_unknown':'CD4 T cells','CD8+_T_naive':'CD8 T cells','CD8+_T_GZMBhi':'CD8 T cells','CD8+_T_GZMKhi':'CD8 T cells','CD8+_T_unknown':'CD8 T cells','CD16+_NK':'NK cells','CD56+_NK':'NK cells','NK_unknown':'NK cells','CD14+_Monocyte':'CD14 monocytes','CD16+_Monocyte':'FCGR3A monocytes','cDC2':'dendritic cells','cDC1':'dendritic cells','pDC':'dendritic cells','DC_SIGLEC6hi':'dendritic cells','Platelet':'platelet or megakaryocyte lineage'}
EXCLUDED=['T_unknown','Myeloid_unknown','MAIT','gdT_GZMKhi','gdT_GZMBhi','ILC','dnT','Plasma_Cell','CD34_HSPC']
CONTROLS={'LONZA3038016','LONZA3038099','LONZA3038097','LONZA3038306','LONZA3061635','LONZA3030004'}
FIELDS={'donor_id':'donor_id','country':'Country','population_group':'self_reported_ethnicity','sample_id':'sample_id','library_id':'library_id','author_label':'author_cell_type','disease':'disease','sex':'sex','age':'development_stage','tissue':'tissue','is_primary_data':'is_primary_data'}

def feasibility():
 prior=set()
 for p in [ROOT/'experiments/CB-015-aida-unseen-pilot/sampling_manifest.csv.gz',ROOT/'experiments/CB-018-cb015-corrected-b-sensitivity/sampling_manifest.csv.gz']:
  prior.update(pd.read_csv(p,usecols=['donor_id']).donor_id.astype(str))
 with h5py.File(ASSET,'r') as h:
  obs=h['obs']; meta=pd.DataFrame({k:read_h5_column(obs,v) for k,v in FIELDS.items()})
 for c in FIELDS:
  if c!='is_primary_data': meta[c]=meta[c].where(meta[c].notna(),'unknown').astype(str)
 primary=np.array([v is True or str(v).lower()=='true' for v in meta.is_primary_data])
 scope=meta[(~meta.donor_id.isin(CONTROLS))&(meta.disease=='normal')&primary&meta.country.isin(['JP','KR','SG','TH'])].copy()
 observed=sorted(scope.author_label.unique()); listed=sorted(list(MAP)+EXCLUDED)
 scope['broad_label']=scope.author_label.map(MAP); mapped=scope[scope.broad_label.notna()]
 rows=[]
 for donor,g in mapped.groupby('donor_id'):
  counts=g.broad_label.value_counts().to_dict(); samples=sorted(g.sample_id.unique()); libs=tuple(sorted(g.library_id.unique()))
  consistent=g.country.nunique()==g.population_group.nunique()==g.sex.nunique()==g.age.nunique()==1
  present=all(str(x).strip() not in ('','unknown','nan','None') for x in [donor,g.country.iloc[0],g.population_group.iloc[0],g.sex.iloc[0],g.age.iloc[0]]+list(samples)+list(libs))
  rows.append(dict(country=g.country.iloc[0],population_group=g.population_group.iloc[0],sex=g.sex.iloc[0],library_set=libs,min_class_cells=min(counts.get(x,0) for x in CLASSES),prior=donor in prior,eligible=bool(consistent and present and donor not in prior and all(counts.get(x,0)>=5 for x in CLASSES))))
 d=pd.DataFrame(rows); out={}
 for country,g in d.groupby('country'):
  e=g[g.eligible]; per_set=e.groupby('library_set').size(); all_sets=g.library_set.nunique()
  out[country]=dict(eligible_donors=int(len(e)),library_sets_total=int(all_sets),library_sets_with_eligible_donor=int(len(per_set)),max_library_disjoint_donors=int(len(per_set)),eligible_per_occupied_set_min=int(per_set.min()),eligible_per_occupied_set_median=float(per_set.median()),eligible_per_occupied_set_max=int(per_set.max()),eligible_by_sex={str(k):int(v) for k,v in e.sex.value_counts().sort_index().items()},eligible_by_population_group={str(k):int(v) for k,v in e.population_group.value_counts().sort_index().items()},min_class_cells_quantiles={str(q):float(e.min_class_cells.quantile(q)) for q in [0,.25,.5,.75,1]})
 return dict(observed_author_labels=observed,unlisted=sorted(set(observed)-set(listed)),listed_absent=sorted(set(listed)-set(observed)),prior_donors_excluded_count=len(prior),by_country=out,total_max_library_disjoint_donors=int(sum(v['max_library_disjoint_donors'] for v in out.values())),donor_selection_performed=False,sampling_performed=False,performance_inspected=False)

def donor_diffs(exp):
 p=pd.read_csv(ROOT/f'experiments/{exp}/predictions_full_probabilities.csv.gz')
 p['d_scgpt']=p.scgpt_correct.astype(int)-p.logistic_correct.astype(int)
 p['d_geneformer']=p.geneformer_correct.astype(int)-p.logistic_correct.astype(int)
 g=p.groupby('donor_id').agg(n=('d_scgpt','size'),scgpt=('d_scgpt','mean'),geneformer=('d_geneformer','mean'),var_scgpt=('d_scgpt','var'),var_geneformer=('d_geneformer','var'))
 cov=p.groupby('donor_id').apply(lambda x: x.d_scgpt.cov(x.d_geneformer)); g['cov_diffs']=cov
 return g

def planning(g):
 out={}
 for m in ['scgpt','geneformer']:
  within=float((g[f'var_{m}']/g.n).mean()); total=float(g[m].var(ddof=1)); between=max(total-within,0)
  out[m]=dict(mean=float(g[m].mean()),sd=float(g[m].std(ddof=1)),within_var_at_observed_n=within,between_var=between,projected_sd_n96=float(np.sqrt(between+float(g[f'var_{m}'].mean())/96)),projected_sd_n72=float(np.sqrt(between+float(g[f'var_{m}'].mean())/72)))
 out['correlation']=float(g.scgpt.corr(g.geneformer)); out['donors']=int(len(g)); out['cells_per_donor_mean']=float(g.n.mean())
 within_cov=float((g['cov_diffs']/g.n).mean()); between_cov=float(g.scgpt.cov(g.geneformer)-within_cov)
 for n in [72,96]:
  cov_n=between_cov+float(g['cov_diffs'].mean())/n; out[f'projected_correlation_n{n}']=float(cov_n/(out['scgpt'][f'projected_sd_n{n}']*out['geneformer'][f'projected_sd_n{n}']))
 return out

def simulate(n,means,sds,corr,seed=20261222,reps=200000):
 rng=np.random.default_rng(seed); cov=np.array([[sds[0]**2,corr*sds[0]*sds[1]],[corr*sds[0]*sds[1],sds[1]**2]])
 x=rng.multivariate_normal(means,cov,size=(reps,n)); mean=x.mean(1); sd=x.std(1,ddof=1); t=mean/(sd/np.sqrt(n)); p=2*stats.t.sf(np.abs(t),n-1)
 # Holm for two tests. Smaller p threshold .025 larger .05.
 order=np.argsort(p,axis=1); holm=np.empty_like(p,dtype=bool)
 holm[np.arange(reps),order[:,0]]=p[np.arange(reps),order[:,0]]<.025
 holm[np.arange(reps),order[:,1]]=holm[np.arange(reps),order[:,0]]&(p[np.arange(reps),order[:,1]]<.05)
 crit=stats.t.ppf(.975,n-1); ci_hi=mean+crit*sd/np.sqrt(n); ci_lo=mean-crit*sd/np.sqrt(n)
 material_dis=(mean<=-.01)&(ci_hi<0)&holm; material_adv=(mean>=.01)&(ci_lo>0)&holm
 return dict(per_endpoint_material_disadvantage=[float(x) for x in material_dis.mean(0)],joint_both_material_disadvantage=float(material_dis.all(1).mean()),any_material_disadvantage=float(material_dis.any(1).mean()),per_endpoint_material_advantage=[float(x) for x in material_adv.mean(0)],joint_both_material_advantage=float(material_adv.all(1).mean()),per_endpoint_nonzero_disadvantage_ci_and_holm=[float(x) for x in ((ci_hi<0)&holm).mean(0)],joint_both_nonzero_disadvantage_ci_and_holm=float(((ci_hi<0)&holm).all(1).mean()),per_endpoint_ci_entirely_below_minus_0_01=[float(x) for x in (ci_hi<-.01).mean(0)])

def main():
 started=time.time(); OUT.mkdir(parents=True,exist_ok=True)
 feas=feasibility(); g18=donor_diffs('CB-018-cb015-corrected-b-sensitivity'); g15=donor_diffs('CB-015-aida-unseen-pilot')
 plan=planning(g18); plan15=planning(g15)
 scenarios={}
 base_means=[plan['scgpt']['mean'],plan['geneformer']['mean']]; base_sds=[plan['scgpt']['sd'],plan['geneformer']['sd']]
 proj_sds=[plan['scgpt']['projected_sd_n72'],plan['geneformer']['projected_sd_n72']]
 for label,n,means,sds,corr in [
  ('n47_observed_planning_means_base_sd',47,base_means,base_sds,plan['correlation']),
  ('n47_observed_planning_means_cap12_projected_sd_n72',47,base_means,proj_sds,plan['projected_correlation_n72']),
  ('n47_delta_minus_0.01_base_sd',47,[-.01,-.01],base_sds,plan['correlation']),
  ('n47_delta_minus_0.01_cap12_projected_sd_n72',47,[-.01,-.01],proj_sds,plan['projected_correlation_n72']),
  ('n47_delta_minus_0.015_cap12_projected_sd_n72',47,[-.015,-.015],proj_sds,plan['projected_correlation_n72']),
  ('n47_delta_minus_0.02_cap12_projected_sd_n72',47,[-.02,-.02],proj_sds,plan['projected_correlation_n72']),
  ('n46_observed_planning_means_cap12_projected_sd_n72',46,base_means,proj_sds,plan['projected_correlation_n72']),
  ('n60_delta_minus_0.01_cap12_projected_sd_n72_reference',60,[-.01,-.01],proj_sds,plan['projected_correlation_n72']),
  ('n47_null_base_sd',47,[0,0],base_sds,plan['correlation']),('n47_null_cap12_projected_sd_n72',47,[0,0],proj_sds,plan['projected_correlation_n72'])]:
  scenarios[label]=simulate(n,means,sds,corr)
 # Analytic detectable delta 80 90 percent Holm worst alpha .025 normal approx.
 detectable={}
 for label,sd in [('scgpt_base',base_sds[0]),('geneformer_base',base_sds[1]),('scgpt_cap12_n72',proj_sds[0]),('geneformer_cap12_n72',proj_sds[1])]:
  detectable[label]={f'power_{int(p*100)}_holm_worst_alpha':float((stats.norm.ppf(.9875)+stats.norm.ppf(p))*sd/np.sqrt(47)) for p in [.8,.9]}
 result=dict(experiment_id='CB-024-R1',purpose='protocol feasibility and planning power only',biological_evidence=False,planning_simulation_only=True,feasibility=feas,planning_inputs_cb018_exploratory=plan,planning_inputs_cb015_exploratory_sensitivity=plan15,scenarios=scenarios,detectable_delta_n47=detectable,country_equal_weight_effective_sample_size=float(1/sum(.0625/x for x in [10,11,22,4])),singapore_share_of_47=22/47,runtime_seconds=time.time()-started,paid_api_spend_usd=0,performance_inspected=False,sampling_performed=False)
 (OUT/'power_feasibility.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__': main()
