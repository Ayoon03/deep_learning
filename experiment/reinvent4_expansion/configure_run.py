"""Write explicit REINVENT settings and immutable input identities; no fitting."""
from pathlib import Path
import datetime
import hashlib
import json
import pandas as pd

BASE = Path(__file__).resolve().parent
PROJECT = BASE.parent.parent
CHEM_PYTHON = Path('C:/Python314/python.exe')
GEN_PYTHON = Path('C:/Users/DS/miniconda3/envs/reinvent4/python.exe')
DOCK_PYTHON = PROJECT / 'experiment/admet_ai/.venv/Scripts/python.exe'
REINVENT = GEN_PYTHON.parent / 'Scripts/reinvent.exe'
PRIOR = BASE / 'priors/pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior'
SEED = 20261206


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(4*1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def literal(value):
    return json.dumps(str(value).replace('\\', '/'), ensure_ascii=False)


def write_rl(path, agent, checkpoint, prefix, steps=10, batch=8):
    text = f'''run_type = "staged_learning"
device = "cuda:0"
json_out_config = {literal(path.with_suffix('.resolved.json'))}
tb_logdir = {literal(BASE/'rl/tensorboard'/path.stem)}

[parameters]
prior_file = {literal(PRIOR)}
agent_file = {literal(agent)}
smiles_file = {literal(BASE/'seeds.smi')}
summary_csv_prefix = {literal(prefix)}
use_checkpoint = false
purge_memories = true
batch_size = {batch}
sample_strategy = "multinomial"
temperature = 1.0
distance_threshold = 99999
randomize_smiles = false
isomeric_smiles = true
tb_isim = false

[learning_strategy]
type = "dap"
sigma = 128
rate = 0.0001

[[stage]]
chkpt_file = {literal(checkpoint)}
termination = "null"
max_steps = {steps}
min_steps = 0

[stage.scoring]
type = "geometric_mean"

[[stage.scoring.component]]
[stage.scoring.component.ExternalProcess]
'''
    for name, prop in [('Frozen mixed MLP', 'activity'), ('Ro5 desirability', 'ro5'),
                       ('PAINS free', 'pains_free'), ('SA desirability', 'sa_desirability')]:
        text += f'''\n[[stage.scoring.component.ExternalProcess.endpoint]]
name = {literal(name)}
weight = 1.0
params.executable = {literal(CHEM_PYTHON)}
params.args = {literal('"' + (BASE/'score_frozen.py').as_posix() + '"')}
params.property = {literal(prop)}
'''
    path.write_text(text, encoding='utf-8', newline='\n')


def write_sampling(path, agent, output, per_parent=1000):
    text = f'''run_type = "sampling"
device = "cuda:0"
json_out_config = {literal(path.with_suffix('.resolved.json'))}

[parameters]
model_file = {literal(agent)}
smiles_file = {literal(BASE/'seeds.smi')}
output_file = {literal(output)}
num_smiles = {per_parent}
sample_strategy = "multinomial"
temperature = 1.0
unique_molecules = false
randomize_smiles = false
'''
    path.write_text(text, encoding='utf-8', newline='\n')


def main():
    for sub in ['configs', 'logs', 'rl', 'sampling', 'scoring', 'priors']:
        (BASE/sub).mkdir(parents=True, exist_ok=True)
    seeds = pd.read_parquet(PROJECT/'experiment/final_selection/final_candidates_5.parquet')
    seeds = seeds[['candidate_label', 'chembl_id', 'model_smiles', 'affinity', 'CNNscore',
                   'CNNaffinity', 'ligand_efficiency_docking', 'jh2_mixed_classifier_score']]
    assert seeds.candidate_label.tolist() == ['A01', 'A07', 'A09', 'A10', 'B10']
    seeds.to_csv(BASE/'seed_structures.csv', index=False)
    (BASE/'seeds.smi').write_text('\n'.join(seeds.model_smiles)+'\n', encoding='utf-8')
    jobs = []
    agent = PRIOR
    for i in range(5):
        chkpt = BASE/f'rl/chunk-{i:03d}.chkpt'
        config = BASE/f'configs/rl-{i:03d}.toml'
        write_rl(config, agent, chkpt, BASE/f'rl/chunk-{i:03d}')
        jobs.append(dict(index=i, config=str(config), checkpoint=str(chkpt), seed=SEED+i,
                         steps=10, generated_per_step=40))
        agent = chkpt
    sampling = []
    for i in range(20):
        config = BASE/f'configs/sampling-{i:03d}.toml'
        output = BASE/f'sampling/round-{i:03d}.csv'
        write_sampling(config, agent, output)
        sampling.append(dict(index=i, config=str(config), output=str(output), seed=SEED+1000+i,
                             raw_attempts=5000))
    write_sampling(BASE/'configs/smoke_sampling.toml', PRIOR, BASE/'sampling/smoke.csv', 2)
    write_rl(BASE/'configs/smoke_rl.toml', PRIOR, BASE/'rl/smoke.chkpt', BASE/'rl/smoke', 1, 1)
    prod = PROJECT/'experiment/activity_model/enhancement/production'
    policy = dict(status='configured_not_executed', created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        generator='REINVENT4 Mol2Mol', generator_version='4.8.24',
        source_commit='3cf206ea5b385ac955dc44bbae6063b55ee31e0a',
        prior=str(PRIOR), prior_expected_md5='97a16081c3b5897b9e900d2f448e0bf6',
        frozen_predictive_model='jh2_mixed_classifier_MLP', predictive_training=False,
        generator_adaptation='DAP RL, five predeclared 10-step chunks with fresh Adam per chunk; prior fixed',
        rl_resume='Resume from last fully completed chunk. Rerun interrupted chunk from its input agent and fixed seed; not bitwise continuation of Adam/RNG.',
        rl_jobs=jobs, sampling_jobs=sampling,
        target_unique_valid_structures=20000, minimum_target_unique_valid_structures=10000,
        max_raw_sampling_attempts=100000, per_parent_attempts_per_round=1000,
        raw_sampling_includes_invalid_duplicates=True,
        rewards=dict(aggregation='equal-weight geometric mean of four components',
            activity='unchanged frozen MLP sigmoid score; larger preferred',
            ro5='1/(1+number of violations); MW>500, cLogP>5, HBD>5, HBA>10',
            pains='1 if no match in RDKit PAINS A+B+C (480 patterns), else0',
            sa='clip((10-SA_score)/9,0,1); original RDKit Ertl-Schuffenhauer SA; lower rawSA preferred'),
        filters=dict(activity_min=0.1, ro5_max_violations=1, organic='same original-source metal/carbon/dummy-atom rules',
                     pains='no matches', novelty='no exact parent or stereo/isotope-free connectivity match in ALL ChEMBL37 rows'),
        selection=dict(max_docking_structures=1000, ranking=['reward descending','activity descending','SA ascending','SMILES ascending'],
                       no_new_SA_threshold=True, no_ADMET_or_solubility_filter=True,
                       insufficient_eligible_policy='record shortfall, dock all eligible up to1000; never relax filters or fabricate rows'),
        final_candidate_confirmation=False,
        docking=dict(receptor='experiment/receptor/8S9A_A_receptor.pdb', box='experiment/receptor/docking_box.json',
                     size_A=[22,22,22],cnn_scoring='rescore',exhaustiveness=16,seed=20261130,num_modes=9,shard_size=100),
        seed=SEED, chemistry_python=str(CHEM_PYTHON), generator_python=str(GEN_PYTHON), docking_python=str(DOCK_PYTHON),
        source_sha256={str(p.relative_to(PROJECT)):sha(p) for p in [
            PROJECT/'experiment/final_selection/final_candidates_5.parquet',
            prod/'jh2_mixed_classifier_MLP.pt',prod/'jh2_mixed_classifier_scaler.json',
            PROJECT/'experiment/activity_model/model_features.py',
            PROJECT/'experiment/receptor/8S9A_A_receptor.pdb', PROJECT/'experiment/receptor/docking_box.json']})
    p=BASE/'run_policy.json'
    if p.exists():
        old=json.loads(p.read_text(encoding='utf-8'))
        policy['created_utc']=old['created_utc']
        assert old==policy, 'Existing policy differs; do not mix runs'
    else:
        p.write_text(json.dumps(policy,indent=2,ensure_ascii=False),encoding='utf-8')
    print('CONFIGURED: Mol2Mol 50 RL steps; up to20000 unique valid structures; top1000 eligible docking')


if __name__=='__main__':
    main()
