"""Summarize coverage evidence without copying expressions into reports."""
from collections import Counter,defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import statistics

from wolfsymb_neural import kernel
from wolfsymb_neural.data.benchmark_corpus_v2 import verify_frozen

ROOT=Path(__file__).resolve().parents[1]


def main():
    directory=ROOT/'local/benchmark-coverage-v2-r2'
    integrity=verify_frozen(directory)
    manifest=json.loads((directory/'manifest.json').read_text())
    types={row['id']:row for row in manifest['identity']['registry']['templates']}
    counts=Counter(); swell=defaultdict(list); reference_checks=0
    for split,shard in manifest['shards'].items():
        with gzip.open(directory/shard['path'],'rt') as stream:
            for line in stream:
                row=json.loads(line); info=types[row['template']]
                counts[(split,info['category'],row['size']['stratum'])]+=1
                if row['reference_check'] is not None:
                    assert row['reference_check']['accepted']; reference_checks+=1
                if info['category']=='natural_swell':
                    p=row['size']['provenance']
                    if 'source_cbor' in p:
                        source_size=kernel.ws.leaf_count(kernel.decode(p['source_cbor']))
                    else:
                        source_size=sum(kernel.ws.leaf_count(kernel.decode(e)) for e in p['diagonal_cbor']+p['rhs_cbor'])
                        source_size+=2*(p['dimension']-1)*kernel.ws.leaf_count(kernel.decode(p['off_diagonal_cbor']))
                    swell[(split,p['operation'])].append(row['size']['leaf_count']/source_size)
    report={'schema':'coverage-checkpoint/2','corpus_id':integrity['corpus_id'],'integrity':integrity,
            'kernel_at_construction':manifest['identity']['kernel'],'source_sha256':manifest['identity']['source_sha256'],
            'freeze_manifest_sha256':hashlib.sha256((directory/'manifest.json').read_bytes()).hexdigest(),
            'audit':manifest['audit'],'category_size_counts':[{'split':s,'category':c,'stratum':g,'tasks':v} for (s,c,g),v in sorted(counts.items())],
            'natural_growth':[{'split':s,'operation':op,'tasks':len(v),'median_output_to_source_leaves':statistics.median(v)} for (s,op),v in sorted(swell.items())],
            'reference_checks':reference_checks,'coverage_review':'coverage_v2_review.json',
            'scope':'construction provenance and exact/renaming family separation; original v1 freeze preserved',
            'synthetic_only':True,'extracted_research_inputs':0,'trained_models':0,'phase_B_gate_met':False,
            'remaining':'real-input adapters/shortage audit and cold-cache Mathematica observations; no production or neural benefit claim'}
    (ROOT/'reports/coverage_checkpoint.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'corpus_id':integrity['corpus_id'],'tasks':manifest['audit']['tasks'],
                      'families':manifest['audit']['families'],'reference_checks':reference_checks},indent=2))


if __name__=='__main__': main()
