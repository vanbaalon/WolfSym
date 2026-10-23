import hashlib
import json

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data.dataset import audit_dataset, generate_dataset, read_rows
from wolfsymb_neural.data.generators import GeneratorConfig, family_descriptor, generate_family
from wolfsymb_neural.serialization import canonical_json, digest_json


def test_seed_replay_and_family_assignment_before_descendants(tmp_path):
    config = GeneratorConfig(count=30, seed=101)
    a, b = tmp_path / "a", tmp_path / "b"
    one = generate_dataset(a, config)
    two = generate_dataset(b, config)
    assert one["dataset_id"] == two["dataset_id"]
    assert (a / "tasks.jsonl").read_bytes() == (b / "tasks.jsonl").read_bytes()
    report = audit_dataset(a)
    assert report["passed"] and report["cross_split_leakage"] == 0
    assert set(report["generator_counts"]) == {"g1", "g2", "g3"}
    for family in read_rows(a / "families.jsonl"):
        assert family["split"] == family_descriptor(config.seed, family["index"])["split"]


def test_worker_count_does_not_change_dataset(tmp_path):
    config = GeneratorConfig(count=24, seed=103)
    serial, parallel = tmp_path / "serial", tmp_path / "parallel"
    one = generate_dataset(serial, config, workers=1)
    two = generate_dataset(parallel, config, workers=2)
    assert one["dataset_id"] == two["dataset_id"]
    assert (serial / "tasks.jsonl").read_bytes() == (parallel / "tasks.jsonl").read_bytes()
    assert audit_dataset(parallel)["passed"]


def test_generator_natural_operations_and_rational_checks():
    config = GeneratorConfig(count=30)
    kinds = set()
    for index in (2, 5, 8):
        family, rows = generate_family((config, index))
        kinds.add(family["provenance"]["operation"])
        assert rows
        assert all(row["generator"] == "g3" for row in rows)
    assert kinds == {"diff_x", "jacobian_y", "series_coefficient_x2_at_0"}


def test_corrupt_shard_rejected(tmp_path):
    generate_dataset(tmp_path / "data", GeneratorConfig(count=6))
    path = tmp_path / "data/tasks.jsonl"
    path.write_bytes(path.read_bytes() + b"{}\n")
    with pytest.raises(ValueError, match="checksum"):
        audit_dataset(tmp_path / "data")


def test_recomputed_hashes_do_not_hide_family_leakage(tmp_path):
    directory = tmp_path / "data"
    generate_dataset(directory, GeneratorConfig(count=6))
    path = directory / "tasks.jsonl"
    rows = list(read_rows(path))
    rows[0]["split"] = "test" if rows[0]["split"] != "test" else "train"
    rows[0]["id"] = digest_json({key: value for key, value in rows[0].items() if key != "id"})
    path.write_text("".join(canonical_json(row) + "\n" for row in rows))
    manifest_path = directory / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["tasks_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest["dataset_id"] = digest_json({key: manifest[key] for key in
                                          ("schema", "config_digest", "tasks_sha256", "families_sha256")})
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="family split"):
        audit_dataset(directory)


def test_no_overwrite_or_evaluation_label_admission(tmp_path):
    directory = tmp_path / "data"
    generate_dataset(directory, GeneratorConfig(count=6))
    with pytest.raises(FileExistsError):
        generate_dataset(directory, GeneratorConfig(count=6))
    path = directory / "manifest.json"
    manifest = json.loads(path.read_text())
    manifest["purpose"] = "evaluation_only"
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="evaluation results"):
        audit_dataset(directory)


@pytest.mark.parametrize("kwargs", [{"count": 0}, {"seed": -1}, {"max_leaves": 9}, {"count": True}])
def test_generator_configuration_bounds(kwargs):
    with pytest.raises(ValueError):
        GeneratorConfig(**kwargs)
