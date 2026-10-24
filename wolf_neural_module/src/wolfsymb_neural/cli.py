import argparse
import json
import sys
from pathlib import Path

from .contracts import Budget, Goal, MEASURES
from .errors import NeuralModuleError
from .serialization import load_json


def _expression_options(parser):
    parser.add_argument("expression", help="quoted exact expression")
    parser.add_argument("--dialect", choices=("surface", "core", "mathematica"), default="surface")
    parser.add_argument("--strategy", choices=("b0", "b1", "b2", "b3", "b4", "neural"), default="b2")
    parser.add_argument("--backend", choices=("auto", "python", "native"), default="auto")
    parser.add_argument("--model", type=Path, help="explicit engineering checkpoint directory; requires --strategy neural")
    parser.add_argument("--catalogue", choices=("v1", "v2", "v3"), default="v1")
    parser.add_argument("--required-form", choices=("common_denominator_factored",))
    parser.add_argument("--measure", choices=MEASURES, default="leaf_count")
    parser.add_argument("--seconds", type=float, default=1.0)
    parser.add_argument("--max-states", type=int, default=64)
    parser.add_argument("--max-actions", type=int, default=256)
    parser.add_argument("--max-depth", type=int, default=6)
    parser.add_argument("--max-candidates", type=int, default=64)
    parser.add_argument("--max-subsets", type=int, default=64)
    parser.add_argument("--max-terms", type=int, default=10_000)
    parser.add_argument("--json", action="store_true", help="emit the replayable result document")
    parser.add_argument("--output", type=Path, help="write a replayable result document")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="wsn", description="Checked exact-kernel simplification baselines")
    commands = parser.add_subparsers(dest="command", required=True)
    system = commands.add_parser("system").add_subparsers(dest="system_command", required=True)
    check_parser = system.add_parser("check")
    check_parser.add_argument("--json", action="store_true")
    check_parser.add_argument("--mlx", action="store_true", help="explicitly run optional GPU/gradient smoke checks")
    check_parser.add_argument("--output", type=Path)
    _expression_options(commands.add_parser("simplify"))
    _expression_options(commands.add_parser("baseline"))
    commands.add_parser("replay").add_argument("trace", type=Path)
    generate = commands.add_parser("generate")
    generate.add_argument("--output", type=Path, required=True)
    generate.add_argument("--count", type=int, default=2000)
    generate.add_argument("--seed", type=int, default=20261023)
    generate.add_argument("--workers", type=int, default=1)
    generate.add_argument("--max-leaves", type=int, default=200)
    commands.add_parser("audit").add_argument("dataset", type=Path)
    authored=commands.add_parser('authored').add_subparsers(dest='authored_command',required=True)
    authored_build=authored.add_parser('build')
    authored_build.add_argument('directory',type=Path)
    authored_build.add_argument('--variants',type=int,choices=(1,10),default=1)
    authored_build.add_argument('--seconds',type=float,default=300)
    authored_status=authored.add_parser('status')
    authored_status.add_argument('directory',type=Path)
    authored_overlap=authored.add_parser('audit-overlap')
    authored_overlap.add_argument('directory',type=Path)
    authored_overlap.add_argument('--corpus',type=Path,nargs='+',required=True)
    authored_overlap.add_argument('--output',type=Path)
    real=commands.add_parser("real").add_subparsers(dest="real_command",required=True)
    inventory=real.add_parser("inventory")
    inventory.add_argument("--output",type=Path,required=True)
    extract=real.add_parser("extract-text")
    extract.add_argument("--output",type=Path,required=True)
    extract.add_argument("--seconds",type=float,default=3600)
    bench = commands.add_parser("bench").add_subparsers(dest="bench_command", required=True)
    isolation = bench.add_parser("audit-templates")
    isolation.add_argument("--samples", type=int, default=8)
    isolation.add_argument("--output", type=Path)
    isolation.add_argument('--registry', choices=('v1','v2'), default='v1')
    corpus = bench.add_parser('build-corpus')
    corpus.add_argument('directory', type=Path)
    corpus.add_argument('--registry', choices=('v1','v2'), default='v1')
    corpus.add_argument('--workers', type=int, default=8)
    corpus.add_argument('--seconds', type=float, default=3600)
    corpus.add_argument('--seed', type=int, default=20261023)
    corpus.add_argument('--train', type=int, default=1500)
    corpus.add_argument('--validation', type=int, default=500)
    corpus.add_argument('--test', type=int, default=500)
    corpus.add_argument('--verification-seconds',type=int,default=30,help='v2 per-task verification ceiling, pinned in the corpus configuration')
    for name in ('audit-corpus', 'freeze-corpus'):
        command = bench.add_parser(name)
        command.add_argument('directory', type=Path)
        command.add_argument('--registry', choices=('v1','v2'), default='v1')
        command.add_argument('--workers', type=int, default=8)
        command.add_argument('--seconds', type=float, default=3600)
    verify_corpus = bench.add_parser('verify-corpus')
    verify_corpus.add_argument('directory', type=Path)
    verify_corpus.add_argument('--registry', choices=('v1','v2'), default='v1')
    prepare = bench.add_parser("prepare", aliases=["mathematica"])
    prepare.add_argument("--dataset", type=Path, required=True)
    prepare.add_argument("--output", type=Path, required=True)
    prepare.add_argument("--count", type=int, default=20)
    prepare.add_argument("--split", choices=("validation", "test"), default="validation")
    prepare.add_argument("--seconds", type=float, default=0.1)
    prepare.add_argument("--max-actions", type=int, default=48)
    prepare.add_argument("--time-limits", type=float, nargs="+", default=[0.1, 1, 10, 100, 300])
    prepare.add_argument("--cache-modes", choices=("cold", "warm"), nargs="+", default=["cold"])
    summary = bench.add_parser("summarize")
    summary.add_argument("suite", type=Path)
    summary.add_argument("report", type=Path)
    summary.add_argument("--output", type=Path)
    garden = commands.add_parser("garden").add_subparsers(dest="garden_command", required=True)
    grow = garden.add_parser("generate")
    grow.add_argument("directory",type=Path)
    grow.add_argument("--families",type=int,default=5000)
    grow.add_argument("--workers",type=int,default=8)
    grow.add_argument("--states",type=int,default=64)
    grow.add_argument("--seconds",type=float,default=3600)
    grow.add_argument("--seed",type=int,default=20261023)
    grow.add_argument('--seed-mode',choices=('legacy','coverage_v2'),default='legacy')
    grow.add_argument('--policy',choices=('bfs','best_first'),default='bfs')
    grow.add_argument('--depth',type=int,default=8)
    grow.add_argument('--actions',type=int,default=2048)
    grow.add_argument('--candidates',type=int,default=16)
    grow.add_argument('--subsets',type=int,default=64)
    grow.add_argument('--teachers',choices=('b2','b3','b4'),nargs='*',default=[])
    grow.add_argument('--teacher-actions',type=int,default=512)
    grow.add_argument('--exclude-template',action='append',default=[])
    for name in ("status","label","audit"):
        garden.add_parser(name).add_argument("directory",type=Path)
    export = garden.add_parser("export")
    export.add_argument("directory",type=Path)
    export.add_argument("--output",type=Path,required=True)
    export.add_argument("--split",choices=("train","validation"),default="train")
    args = parser.parse_args(argv)
    if args.command == "system":
        from .diagnostics import system_report

        report = system_report(mlx=args.mlx)
        if args.output:
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        if args.json:
            print(json.dumps(report, indent=2, allow_nan=False))
        else:
            print(f"Python {report['python']} ({report['machine']})")
            print(f"WolfSymb: {'ready' if report['kernel']['available'] else 'unavailable'}")
            print(f"MLX in this Python environment: {'installed' if report['mlx_installed'] else 'not installed (optional)'}")
            if args.mlx:
                print(f"MLX GPU/gradient/reload: {'passed' if report['mlx_smoke']['passed'] else 'failed'}")
            print("Deterministic search: b0, b1, b2, b3, b4; neural ranking: experimental, requires --model")
            print(f"Native search: {'ready' if report['native_search_available'] else 'unavailable or incompatible'}")
            if not report["kernel"]["available"]:
                print(report["kernel"].get("reason", "kernel capability check failed"))
        return 0 if report["ready"] else 1
    try:
        if args.command=='authored':
            from .data.authored import build,summarize,audit_overlap
            if args.authored_command=='build':
                report=build(args.directory,variants=args.variants,seconds=args.seconds)
            elif args.authored_command=='status':
                identity=json.loads((args.directory/'identity.json').read_text())
                report=summarize(args.directory,identity['variants'])
            else:
                report=audit_overlap(args.directory,args.corpus)
                if args.output:
                    args.output.write_text(json.dumps(report,indent=2)+'\n')
            print(json.dumps(report,indent=2))
            return 0 if report.get('complete',args.authored_command!='build') else 2
        if args.command == 'bench' and args.bench_command == 'audit-templates':
            if args.registry=='v2':
                from .data.benchmark_v2 import audit_registry
            else:
                from .data.benchmark_v1 import audit_registry
            report = audit_registry(samples=args.samples)
            if args.output:
                args.output.write_text(json.dumps(report, indent=2)+'\n')
            print(json.dumps(report, indent=2))
            return 0 if report['passed'] else 2
        if args.command == 'bench' and args.bench_command in ('build-corpus', 'audit-corpus', 'freeze-corpus', 'verify-corpus'):
            if args.registry=='v2':
                from .data.benchmark_corpus_v2 import CorpusConfig, audit_corpus, build_corpus, freeze_corpus, verify_frozen
            else:
                from .data.benchmark_corpus import CorpusConfig, audit_corpus, build_corpus, freeze_corpus, verify_frozen
            command = args.bench_command
            if command == 'build-corpus':
                config = CorpusConfig(args.train, args.validation, args.test, args.seed, args.verification_seconds) if args.registry=='v2' else CorpusConfig(args.train, args.validation, args.test, args.seed)
                report = build_corpus(args.directory, config,
                                      workers=args.workers, seconds=args.seconds)
            elif command == 'verify-corpus':
                report = verify_frozen(args.directory)
            else:
                report = (audit_corpus if command == 'audit-corpus' else freeze_corpus)(
                    args.directory, workers=args.workers, seconds=args.seconds)
            print(json.dumps(report, indent=2))
            return 0 if report.get('passed', report.get('complete', report.get('audit', {}).get('passed', False))) else 2
        from . import kernel

        if args.command == "real":
            from .data.real import inventory,extract_text
            if args.real_command=='inventory':
                report=inventory()
                args.output.parent.mkdir(parents=True,exist_ok=True)
                if args.output.exists(): raise FileExistsError(args.output)
                args.output.write_text(json.dumps(report,indent=2)+'\n')
                report={k:v for k,v in report.items() if k!='files'}|{'file_count':len(report['files'])}
            else: report=extract_text(args.output,seconds=args.seconds)
            print(json.dumps(report,indent=2))
            return 0

        if args.command == "garden":
            from .garden.store import GardenStore
            if args.garden_command == "generate":
                from .garden.builder import generate_garden
                report=generate_garden(args.directory,families=args.families,workers=args.workers,maximum=args.states,
                                       seconds=args.seconds,seed=args.seed,
                                       seed_mode=args.seed_mode,policy=args.policy,max_depth=args.depth,max_actions=args.actions,
                                       max_candidates=args.candidates,max_subsets=args.subsets,teachers=args.teachers,
                                       teacher_actions=args.teacher_actions,excluded=args.exclude_template,
                                       progress=lambda report:print(json.dumps(report),flush=True))
            else:
                with GardenStore(args.directory) as store:
                    if args.garden_command == "label":
                        from .garden.labels import label_family
                        for (family,) in store.db.execute("SELECT id FROM families ORDER BY id").fetchall():
                            label_family(store,family)
                            label_family(store,family,Goal(required_form="common_denominator_factored"))
                        report=store.summary()
                    elif args.garden_command == "export":
                        report=store.export(args.output,args.split)
                    elif args.garden_command == "audit":
                        from .garden.audit import audit
                        report=audit(store)
                    else: report=store.summary()
            print(json.dumps(report,indent=2))
            return 0
        if args.command in {"generate", "audit"}:
            from .data.dataset import audit_dataset, generate_dataset
            from .data.generators import GeneratorConfig

            if args.command == "generate":
                config = GeneratorConfig(count=args.count, seed=args.seed, max_leaves=args.max_leaves)
                generate_dataset(args.output, config, workers=args.workers)
                report = audit_dataset(args.output)
            else:
                report = audit_dataset(args.dataset)
            print(json.dumps(report, indent=2))
            return 0
        if args.command == "bench":
            from .eval.mathematica import prepare_benchmark, summarize_benchmark

            if args.bench_command in {"prepare", "mathematica"}:
                suite = prepare_benchmark(args.dataset, args.output, count=args.count, split=args.split,
                                          budget=Budget(seconds=args.seconds, max_actions=args.max_actions),
                                          time_limits=args.time_limits, cache_modes=args.cache_modes)
                print(f"Frozen {len(suite['tasks'])} evaluation tasks: {suite['suite_id']}")
                print(f"Run {args.output / 'run.wl'} through Wolfbook, then use wsn bench summarize.")
            else:
                report = summarize_benchmark(args.suite, args.report)
                document = json.dumps(report, indent=2) + "\n"
                if args.output:
                    args.output.write_text(document, encoding="utf-8")
                print(document, end="")
            return 0
        if args.command == "replay":
            from .check import replay

            value = replay(load_json(args.trace))
            print(f"Replay accepted: {kernel.text(value)}")
            return 0
        from . import simplify

        expr = kernel.parse(args.expression, args.dialect)
        budget = Budget(seconds=args.seconds, max_states=args.max_states,
                        max_actions=args.max_actions, max_depth=args.max_depth,
                        max_candidates=args.max_candidates, max_terms=args.max_terms, catalogue=args.catalogue,
                        max_subsets=args.max_subsets)
        result = simplify(expr, goal=Goal(args.measure,args.required_form), budget=budget,
                          strategy=args.strategy,backend=args.backend,model=args.model)
        if args.json or args.output:
            document = json.dumps(result.to_dict(), indent=2, allow_nan=False) + "\n"
            if args.output:
                args.output.write_text(document, encoding="utf-8")
            if args.json:
                print(document, end="")
        if not args.json:
            print(kernel.text(result.value))
            print(f"{args.measure}: {result.complexity_before} -> {result.complexity_after}; "
                  f"check: {result.check.trust}/{result.check.independent}; stop: {result.stop_reason}")
            for condition in result.conditions:
                print(f"Condition: {condition['expression']} != 0")
        return 0
    except ImportError as error:
        print(f"wsn: kernel unavailable: {error}", file=sys.stderr)
        return 2
    except OSError as error:
        print(f"wsn: {error}", file=sys.stderr)
        return 2
    except (ValueError, TypeError) as error:
        print(f"wsn: {error}", file=sys.stderr)
        return 2
    except Exception as error:
        if isinstance(error, NeuralModuleError) or hasattr(error, "code"):
            print(f"wsn: {error}", file=sys.stderr)
            return 2
        raise
