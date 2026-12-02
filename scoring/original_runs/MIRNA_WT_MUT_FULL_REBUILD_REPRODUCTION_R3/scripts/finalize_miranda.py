#!/usr/bin/env python3
"""Emit miRanda R3 identity, coverage, and post-run freeze records."""
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
(ROOT / 'identity').mkdir(exist_ok=True)
(ROOT / 'audit').mkdir(exist_ok=True)
(ROOT / 'FREEZE').mkdir(exist_ok=True)

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for part in iter(lambda: f.read(1 << 20), b''): h.update(part)
    return h.hexdigest()

scores = ROOT / 'data/record_level_role_scores_miranda.csv'
pairs = ROOT / 'data/record_level_wt_mut_pairs_miranda.csv'
adapter = ROOT / 'adapters/miranda_adapter.py'
binary = ROOT / 'environments/miranda/bin/miranda'
score_rows = list(csv.DictReader(scores.open()))
pair_rows = list(csv.DictReader(pairs.open()))
coverage_rows = []
for label, predicate in [('ALL', lambda r: True), ('E0', lambda r: r['is_E0'] == 'TRUE'), ('H3', lambda r: r['is_H3'] == 'TRUE')]:
    selected = [r for r in pair_rows if predicate(r)]
    success = sum(r['status'] == 'SUCCESS' for r in selected)
    coverage_rows.append({'model': 'miRanda', 'stratum': label, 'records_expected': len(selected), 'paired_records_success': success, 'coverage': success / len(selected)})
with (ROOT / 'audit/miranda_coverage.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(coverage_rows[0])); w.writeheader(); w.writerows(coverage_rows)
identity = {
    'model': 'miRanda', 'identity_level': 'OFFICIAL_REPRODUCTION', 'model_version': 'miRanda 3.3a',
    'binary_path': str(binary.relative_to(ROOT)), 'binary_sha256': digest(binary),
    'build_source': 'Bioconda package miranda-3.3a-hbdacb55_9; archived recipe audit/miranda_bioconda_recipe.yaml',
    'runtime': 'macOS arm64 native executable',
    'parameters': ['-sc', '0', '-en', '0', '-quiet'],
    'input_transformation': 'Direct uppercase R3 miRNA and reporter/site target RNA sequences, one FASTA query and one FASTA target per request; no padding or flank synthesis.',
    'score_semantics': 'maximum reported single local miRanda alignment score for the request; larger is stronger',
    'orientation': 'raw score retained as oriented score (higher is stronger)',
}
(ROOT / 'identity/miranda_identity.json').write_text(json.dumps(identity, indent=2) + '\n')
freeze = {
    'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'model': 'miRanda', 'model_version': 'miRanda 3.3a',
    'artifact': {'path': str(binary.relative_to(ROOT)), 'sha256': digest(binary)},
    'adapter': {'path': str(adapter.relative_to(ROOT)), 'sha256': digest(adapter)},
    'environment_identity': score_rows[0]['environment_id'],
    'input_sha256': score_rows[0]['input_sha256'],
    'record_level_score_file': {'path': str(scores.relative_to(ROOT)), 'sha256': digest(scores)},
    'pair_table': {'path': str(pairs.relative_to(ROOT)), 'sha256': digest(pairs)},
    'coverage': coverage_rows,
    'score_definition_locked': identity['score_semantics'],
}
(ROOT / 'FREEZE/miranda_freeze.json').write_text(json.dumps(freeze, indent=2) + '\n')
