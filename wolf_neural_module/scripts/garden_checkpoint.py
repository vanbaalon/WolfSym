"""Build, label and audit the 100-family engineering garden; not a scale gate."""
import json
from pathlib import Path
from wolfsymb_neural import Goal,kernel
from wolfsymb_neural.garden.builder import generate_garden
from wolfsymb_neural.garden.labels import label_family
from wolfsymb_neural.garden.audit import audit
from wolfsymb_neural.garden.store import GardenStore

ROOT=Path(__file__).resolve().parents[1]

def main():
    directory=ROOT/'local/garden-engineering-v1'
    generation=generate_garden(directory,families=100,workers=8,maximum=64,seconds=300,
                               progress=lambda r:print(json.dumps(r),flush=True))
    with GardenStore(directory) as store:
        for (family,) in store.db.execute('SELECT id FROM families ORDER BY id').fetchall():
            label_family(store,family)
            label_family(store,family,Goal(required_form='common_denominator_factored'))
        checked=audit(store)
        checks=store.db.execute('SELECT kind,status,count(*) FROM checks GROUP BY kind,status').fetchall()
        per_seed=store.db.execute('SELECT count(*) FROM (SELECT family,source AS node FROM edges UNION SELECT family,target AS node FROM edges UNION SELECT family,root AS node FROM seeds)').fetchone()[0]
        store.db.execute('PRAGMA wal_checkpoint(TRUNCATE)')
    report={'schema':'garden-engineering-checkpoint/1','purpose':'engineering_fixture_only','kernel':kernel.provenance(),
            'generation':generation,'audit':checked,'checks':checks,'sum_per_family_unique_states':per_seed,
            'factories_reviewed':False,'inverse_scramble_control':False,'phase_C_scale_gate_met':False}
    (ROOT/'reports/garden_engineering.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
