"""Summarize the frozen local candidate corpus without copying its inputs."""
import hashlib
import json
from pathlib import Path

from wolfsymb_neural.data.benchmark_corpus import verify_frozen
from wolfsymb_neural.data.benchmark_v1 import audit_registry
from wolfsymb_neural.data.templates import TEMPLATES

ROOT = Path(__file__).resolve().parents[1]


def main():
    directory = ROOT/'local/benchmark-candidate-v3'
    manifest = json.loads((directory/'manifest.json').read_text())
    integrity = verify_frozen(directory)
    original = audit_registry(samples=8, assignments=TEMPLATES)
    candidate = audit_registry(samples=8)
    (ROOT/'reports/template_isolation.json').write_text(json.dumps(
        {'draft_assignment': original, 'candidate_assignment': candidate}, indent=2)+'\n')
    report = {'schema': 'benchmark-checkpoint/1', 'purpose': 'synthetic_research_candidate',
              'corpus_id': integrity['corpus_id'], 'integrity': integrity,
              'freeze_manifest_sha256': hashlib.sha256((directory/'manifest.json').read_bytes()).hexdigest(),
              'config': manifest['identity']['config'], 'kernel_at_construction': manifest['identity']['kernel'],
              'source_sha256': manifest['identity']['source_sha256'], 'audit': manifest['audit'],
              'registry_sample_audit_passed': candidate['passed'],
              'historical_draft_partition_violations': len(original['violations']),
              'scaling': 'shared polynomial coordinate substitution; not an independent natural-swell source',
              'held_out_coverage': 'requires redesign/review of held-out cancellation and natural-swell constructions',
              'baseline_table_scope': '12 development inputs / 120 checked and replayed observations; see stratum_engineering.json',
              'cold_cache_mathematica_observations': 0, 'phase_B_gate_met': False,
              'neural_benefit_claimed': False, 'full_roadmap_complete': False}
    (ROOT/'reports/benchmark_checkpoint.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({'corpus_id': integrity['corpus_id'], 'tasks': integrity['tasks'],
                      'split_counts': manifest['audit']['split_counts'],
                      'stratum_counts': manifest['audit']['stratum_counts'],
                      'families': manifest['audit']['families'], 'phase_B_gate_met': False}, indent=2))


if __name__ == '__main__':
    main()
