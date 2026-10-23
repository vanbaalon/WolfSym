"""Deterministic family admission, integrity manifests and split leakage audit."""

import hashlib
import json
import multiprocessing
import os
import shutil
import tempfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .. import kernel
from ..check import verify
from ..measures import leaf_count
from ..serialization import canonical_json, digest_json, load_json
from .generators import GENERATORS, LIMITS, VERSION, GeneratorConfig, family_descriptor, generate_family

DATASET_SCHEMA = "synthetic-dataset/1"


def _write_rows(path, rows):
    with path.open("w", encoding="utf-8") as stream:
        for row in rows:
            stream.write(canonical_json(row) + "\n")


def _sha256(path):
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def read_rows(path):
    if path.stat().st_size > 512 << 20:
        raise ValueError("dataset exceeds 512 MiB audit limit")
    with path.open("rb") as stream:
        while line := stream.readline((1 << 20) + 1):
            if len(line) > 1 << 20:
                raise ValueError("dataset row exceeds 1 MiB")
            row = json.loads(line)
            # Also rejects duplicate keys and non-finite values: admitted files
            # use canonical JSON, so any alternate encoding is invalid.
            if canonical_json(row).encode("utf-8") + b"\n" != line:
                raise ValueError("dataset row is not canonical JSON")
            yield row


def generate_dataset(output, config=None, *, workers=1):
    config = config or GeneratorConfig()
    output = Path(output)
    if type(workers) is not int or not 1 <= workers <= 8:
        raise ValueError("workers must be an integer from 1 to 8")
    if output.exists():
        raise FileExistsError(f"dataset output already exists: {output}")
    started = time.monotonic()
    families, tasks, canonical_owners = [], [], {}
    rejected = 0
    pool = ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) if workers > 1 else None
    try:
        index = 0
        while len(tasks) < config.count:
            if index >= config.count * 10:
                raise ValueError("could not generate enough distinct families within attempt limit")
            arguments = [(config, i) for i in range(index, index + 24)]
            results = pool.map(generate_family, arguments) if pool else map(generate_family, arguments)
            for family, variants in results:
                # A colliding family is discarded as a whole. Never move a
                # descendant to another split after seeing its canonical form.
                keys = {row["canonical_digest"] for row in variants}
                if keys & canonical_owners.keys():
                    rejected += 1
                    continue
                selected = variants[:config.count - len(tasks)]
                families.append(family)
                tasks.extend(selected)
                for key in keys:
                    canonical_owners[key] = family["family_id"]
                if len(tasks) == config.count:
                    break
            index += 24
    finally:
        if pool:
            pool.shutdown(wait=True, cancel_futures=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f"{output.name}.", dir=output.parent))
    try:
        _write_rows(temporary / "tasks.jsonl", tasks)
        _write_rows(temporary / "families.jsonl", families)
        manifest = {
            "schema": DATASET_SCHEMA, "purpose": "synthetic_research", "generator_version": VERSION,
            "config": config.to_dict(), "config_digest": digest_json(config.to_dict()),
            "tasks_sha256": _sha256(temporary / "tasks.jsonl"),
            "families_sha256": _sha256(temporary / "families.jsonl"),
            "task_count": len(tasks), "family_count": len(families),
            "split_counts": dict(Counter(row["split"] for row in tasks)),
            "generator_counts": dict(Counter(row["generator"] for row in tasks)),
            "kernel": kernel.provenance(),
            "source_sha256": {name: _sha256(Path(__file__).parent / name)
                              for name in ("dataset.py", "generators.py")},
            "execution": {"workers": workers, "elapsed_seconds": time.monotonic() - started,
                          "families_rejected_for_overlap": rejected},
            "split_policy": "family_sha256_buckets_80_10_10_before_descendants",
            "equivalence_grouping": "exact_named_canonical_rational_form",
        }
        manifest["dataset_id"] = digest_json({key: manifest[key] for key in
                                               ("schema", "config_digest", "tasks_sha256", "families_sha256")})
        (temporary / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        os.rename(temporary, output)
    finally:
        if temporary.exists():
            shutil.rmtree(temporary)
    return manifest


def audit_dataset(directory):
    directory = Path(directory)
    manifest = load_json(directory / "manifest.json")
    if manifest["schema"] != DATASET_SCHEMA or manifest["purpose"] != "synthetic_research":
        raise ValueError("not a synthetic dataset; evaluation results cannot be admitted")
    config = GeneratorConfig(**manifest["config"])
    if manifest["config_digest"] != digest_json(config.to_dict()):
        raise ValueError("dataset configuration digest mismatch")
    for name in ("tasks", "families"):
        if _sha256(directory / f"{name}.jsonl") != manifest[f"{name}_sha256"]:
            raise ValueError(f"{name} shard checksum mismatch")
    identity = digest_json({key: manifest[key] for key in
                           ("schema", "config_digest", "tasks_sha256", "families_sha256")})
    if manifest["dataset_id"] != identity:
        raise ValueError("dataset ID mismatch")
    families = {}
    for family in read_rows(directory / "families.jsonl"):
        expected = family_descriptor(config.seed, family["index"])
        if any(family[key] != value for key, value in expected.items()) or family["family_id"] in families:
            raise ValueError("invalid family identity or split assignment")
        families[family["family_id"]] = family
    ids, representations, owners, used_families = set(), set(), {}, set()
    splits, generators = Counter(), Counter()
    for row in read_rows(directory / "tasks.jsonl"):
        if row["schema"] != "synthetic-task/1" or row["purpose"] != "synthetic_research":
            raise ValueError("invalid task schema or purpose")
        payload = {key: value for key, value in row.items() if key != "id"}
        if row["id"] != digest_json(payload) or row["id"] in ids:
            raise ValueError("invalid or duplicate task ID")
        family = families[row["family_id"]]
        if row["split"] != family["split"] or row["generator"] != family["generator"]:
            raise ValueError("descendant crosses family split")
        expr = kernel.decode(row["expression_cbor"])
        kernel.validate(expr, LIMITS)
        if kernel.digest(expr) != row["digest"] or row["digest"] in representations:
            raise ValueError("invalid or duplicate representation")
        cost = leaf_count(expr, LIMITS)
        if cost != row["leaf_count"] or cost > config.max_leaves:
            raise ValueError("invalid task complexity")
        canonical_digest = kernel.digest(kernel.canonical_rational(expr))
        if row["canonical_digest"] != canonical_digest:
            raise ValueError("invalid equivalence-group digest")
        owner = owners.setdefault(canonical_digest, (row["family_id"], row["split"]))
        if owner != (row["family_id"], row["split"]):
            raise ValueError("equivalent inputs cross families or splits")
        expected_conditions = {item["digest"]: item for item in kernel.conditions(expr, LIMITS)}
        conditions = row["conditions"]
        if not isinstance(conditions, list) or len({item["digest"] for item in conditions}) != len(conditions):
            raise ValueError("invalid domain conditions")
        actual = {item["digest"]: item for item in conditions}
        for item in conditions:
            base = kernel.decode(item["expression_cbor"])
            if item != {"kind": "nonzero", "expression": kernel.text(base),
                        "expression_cbor": kernel.encode(base), "digest": kernel.digest(base)}:
                raise ValueError("corrupt domain condition")
        if any(actual.get(key) != item for key, item in expected_conditions.items()):
            raise ValueError("input denominator condition was dropped")
        if row["reference_cbor"] is not None:
            reference = kernel.decode(row["reference_cbor"])
            if leaf_count(reference, LIMITS) != row["reference_complexity"] or not verify(reference, expr, budget=LIMITS).accepted:
                raise ValueError("invalid compact reference")
        elif row["reference_complexity"] is not None:
            raise ValueError("reference complexity without a reference")
        ids.add(row["id"])
        representations.add(row["digest"])
        used_families.add(row["family_id"])
        splits[row["split"]] += 1
        generators[row["generator"]] += 1
    if (len(ids) != manifest["task_count"] or len(ids) != config.count
            or len(families) != manifest["family_count"] or used_families != set(families)
            or dict(splits) != manifest["split_counts"] or dict(generators) != manifest["generator_counts"]):
        raise ValueError("dataset manifest counts disagree with shards")
    return {"schema": "dataset-audit/1", "dataset_id": identity, "passed": True,
            "tasks": len(ids), "families": len(families), "split_counts": dict(splits),
            "generator_counts": dict(generators), "cross_split_leakage": 0,
            "grouping_scope": "exact rational form with existing symbol names; no isomorphism claim"}
