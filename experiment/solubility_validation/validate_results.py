"""Audit saved identities, reference counts, unchanged ADMET policy and report controls."""
from pathlib import Path
import hashlib,json,re,subprocess
import numpy as np,pandas as pd

B=Path(__file__).resolve().parent
ROOT=B.parent.parent
C=pd.read_parquet(B/'candidates_20_updated_solubility.parquet')
R=pd.read_parquet(B/'approved_2579_same_model_logS.parquet')
old=pd.read_parquet(B.parent/'final_candidates/review/reviewed_20_candidates.parquet')
policy=json.loads((B.parent/'admet_ai_full/filter_policy.json').read_text(encoding='utf-8'))
audit=json.loads((B/'preparation_and_prediction_audit.json').read_text(encoding='utf-8'))
rules=pd.read_parquet(B/'solubility_threshold_comparison.parquet')
combined=pd.read_parquet(B/'combined_candidate_counts.parquet')

assert len(R)==2579 and R.id.is_unique and R.smiles.is_unique
assert len(C)==20 and set(C.dock_id)==set(old.dock_id)
for col in old.columns:
    pd.testing.assert_series_equal(C[col],old[col])
assert not C.final_selection_confirmed.any()
for path,digest in audit['source_sha256'].items():
    assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
ref_values=R.professor_pred_logS.to_numpy()
for rule in rules.itertuples():
    if not pd.isna(rule.reference_quantile):
        independent_cut=np.sort(ref_values)[int(np.floor(rule.reference_quantile*(len(R)-1)))]
        assert independent_cut==rule.threshold
    assert int((ref_values>=rule.threshold).sum())==rule.reference_pass_n
    assert int((C.professor_pred_logS_recomputed>=rule.threshold).sum())==rule.candidate_solubility_pass_n
assert np.array_equal(C.professor_approved_2579_percentile>=25,C.proposed_solubility_pass)
assert np.array_equal(C.pass_LE_ge_0p30,C.ligand_efficiency_docking>=.3)

# Reconstruct the old all-30 endpoint policy directly from endpoint percentile columns.
assert len(policy['selected_endpoints'])==30
endpoint_source=B.parent/'final_candidates/review/ADMET_endpoint_decisions_30x20x3.csv'
decisions=pd.read_csv(endpoint_source)
assert len(decisions)==20*30*3
assert (decisions.groupby(['candidate_label','endpoint']).drugbank_percentile.nunique()==1).all()
full_percentiles=decisions[decisions.level=='loose'].pivot(index='candidate_label',columns='endpoint',values='drugbank_percentile').loc[C.candidate_label]
adverse=[]
for endpoint in policy['selected_endpoints']:
    percentile=full_percentiles[endpoint['endpoint']].to_numpy()
    compact_col=endpoint['endpoint']+'_drugbank_approved_percentile'
    if compact_col in C:
        assert np.allclose(percentile,C[compact_col],rtol=0,atol=1e-12)
    assert np.isfinite(percentile).all()
    direction=endpoint['preferred_direction']
    assert direction in ['높음 선호','낮음 선호']
    adverse.append(100-percentile if direction=='높음 선호' else percentile)
worst=np.max(adverse,axis=0)
assert np.allclose(worst,C.worst_directional_percentile_30,rtol=0,atol=1e-12)
for level in policy['strictness_levels']:
    name=level['name']
    assert np.array_equal(worst<=level['adverse_percentile_upper_bound'],C['pass_ADMET_'+name])
    expected=C.proposed_solubility_pass & C.pass_PAINS & C.pass_LE_ge_0p30 & (worst<=level['adverse_percentile_upper_bound'])
    assert np.array_equal(expected,C['proposed_all_criteria_'+name+'_updated'])
    saved=pd.read_parquet(B/('proposed_'+name+'_updated.parquet'))
    assert set(saved.dock_id)==set(C.loc[expected,'dock_id'])
assert set(C.loc[C.combined_reference_P25_strict,'candidate_label'])=={'A01','A09','A10','B10'}
assert int(C.proposed_solubility_pass.sum())==13

# Check local report links and image targets; web references were checked separately.
html=(B/'index.html').read_text(encoding='utf-8')
readme=(B/'README.md').read_text(encoding='utf-8')
targets=re.findall(r'(?:href|src)="([^"]+)"',html)+re.findall(r'\]\(([^)]+)\)',readme)
local_targets=[s for s in targets if not s.startswith(('http:','https:','#'))]
for target in local_targets:
    if target!='validation.json':assert (B/target).exists(),target

# Exercise the generated HTML's actual JS for all policy combinations using a tiny DOM stub.
expected=[]
for rule in rules.itertuples():
    expected.append(dict(rule=rule.rule,level='only',count=rule.candidate_solubility_pass_n))
for r in combined.itertuples():
    expected.append(dict(rule=r.solubility_rule,level=r.ADMET_level,count=r.combined_pass_n))
js=r'''
const fs=require('fs'),vm=require('vm');
const page=fs.readFileSync(process.argv[1],'utf8'),expected=JSON.parse(process.argv[2]);
const nodes={rule:{value:'reference_P25'},level:{value:'strict'},showall:{checked:true},rows:{},counts:{},coverage:{}};
for(const n of Object.values(nodes))n.addEventListener=()=>{};
const sandbox={document:{getElementById:id=>nodes[id]}};vm.createContext(sandbox);
vm.runInContext(page.match(/<script>([\s\S]*?)<\/script>/)[1],sandbox);
let checked=0;
for(const e of expected){for(const all of [true,false]){nodes.rule.value=e.rule;nodes.level.value=e.level;nodes.showall.checked=all;vm.runInContext('update()',sandbox);
const actual=Number(nodes.counts.textContent.match(/20개 중 (\d+)개/)[1]);
const rows=(nodes.rows.innerHTML.match(/<tr /g)||[]).length;
if(actual!==e.count||rows!==(all?20:e.count))throw Error(JSON.stringify({e,actual,rows,all}));checked++;}}
process.stdout.write(JSON.stringify({javascript_policy_checks:checked,pass:true}));
'''
result=subprocess.run(['node','-e',js,str(B/'index.html'),json.dumps(expected)],capture_output=True,text=True,check=True)
ui=json.loads(result.stdout)
report=dict(passed=True,reference_rows=2579,candidate_rows=20,all_original_candidate_columns_unchanged=True,
    source_files_and_model_hashes_unchanged=True,all_30_ADMET_endpoint_policy_recomputed_and_matched=True,
    empirical_quantile_counts_verified=True,proposed_percentile_and_raw_cutoff_agree_on_candidates=True,
    candidate_subset_files_match_decisions=True,local_report_links_verified=len(local_targets),
    all_30_endpoint_source=str(endpoint_source.relative_to(ROOT)),
    all_30_endpoint_source_sha256=hashlib.sha256(endpoint_source.read_bytes()).hexdigest(),
    **ui,final_candidates_confirmed=False)
(B/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False))
