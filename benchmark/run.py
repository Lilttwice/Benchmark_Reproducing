"""Run the independent conservation benchmark with python -m benchmark.run."""

import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path
import platform
import shutil
import tempfile

import numpy as np
import scipy

from .metrics import evaluate, fit_threshold, spearman
from .scorers import LOCK, METHODS, PIN, Scorers, digest, fasta
from .simulate import MASTER_SEED, families, sequence_records, variants

METRICS = ("sensitivity", "specificity", "spearman", "coverage", "common_coverage", "all_positive_recall")


def write_table(path, rows):
    rows = iter(rows)
    first = next(rows)
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(first), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        def write(row):
            writer.writerow({k: ("NA" if not np.isfinite(v) else format(v, ".17g"))
                             if isinstance(v, (float, np.floating)) else v for k, v in row.items()})
        write(first)
        for row in rows:
            write(row)


def summarize(rows, keys, metrics):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    for strata, group in sorted(groups.items()):
        record = dict(zip(keys, strata), families=len(group))
        for metric in metrics:
            values = np.array([r[metric] for r in group])
            finite = values[np.isfinite(values)]
            record[metric] = finite.mean() if len(finite) else np.nan
            record[metric + "_sd"] = finite.std(ddof=1) if len(finite) > 1 else np.nan
            record[metric + "_n"] = len(finite)
        yield record


def paired_effects(rows):
    """Stratified paired family bootstrap for SCAW minus ordinary RVNE."""
    grouped = defaultdict(lambda: defaultdict(dict))
    for r in rows:
        if r["method"] in ("RVNE", "SCAW-RVNE"):
            grouped[(r["layout"], r["gap"])][(r["N"], r["L"], r["divergence"], r["family"])][r["method"]] = r
    rng = np.random.default_rng(14923)
    for (layout, gap), pairs in sorted(grouped.items()):
        for metric in ("spearman", "sensitivity", "specificity"):
            cells = defaultdict(list)
            for key, pair in pairs.items():
                delta = pair["SCAW-RVNE"][metric] - pair["RVNE"][metric]
                if np.isfinite(delta):
                    cells[key[:3]].append(delta)
            eligible = sum(map(len, cells.values()))
            point = low = high = np.nan
            if eligible:
                totals = np.zeros(2000)
                for vals in cells.values():
                    totals += rng.choice(vals, size=(2000, len(vals)), replace=True).sum(axis=1)
                point = sum(sum(vals) for vals in cells.values()) / eligible
                low, high = np.quantile(totals / eligible, [0.025, 0.975])
            yield dict(layout=layout, gap=gap, metric=metric, families=eligible,
                       scaw_minus_rvne=point, bootstrap_low=low, bootstrap_high=high)


def run(out, scorer, dev_reps, test_reps, save_sites):
    dev = defaultdict(list)
    dev_truth = []
    rows, gap_pairs, inputs = [], [], []
    max_error = 0.
    thresholds = {}
    for split, count in (("development", dev_reps), ("test", test_reps)):
        for family in families(split, count):
            for layout, gap, order, variable, rates, matrix in variants(family):
                if split == "development" and (layout, gap) != ("blocks", "clean"):
                    continue
                records = sequence_records(matrix)
                scores, error = scorer.score(records)
                max_error = max(max_error, error)
                common = np.logical_and.reduce([np.isfinite(scores[m]) for m in METHODS])
                meta = dict(family=family.name, N=family.depth, L=family.length,
                            divergence=family.divergence, layout=layout, gap=gap)
                truth_bytes = "".join(f"{i}\t{int(y)}\t{r:.17g}\n" for i, y, r in zip(order, variable, rates)).encode()
                inputs.append(dict(split=split, **meta, fasta_sha256=digest(fasta(records).encode()),
                                   truth_sha256=digest(truth_bytes), ref_batch_max_error=error))
                if save_sites:
                    directory = out / "sites" / family.name / f"{layout}-{gap}"
                    directory.mkdir(parents=True)
                    (directory / "alignment.fa").write_text(fasta(records))
                    write_table(directory / "sites.tsv", (
                        dict(position=i + 1, source_position=int(order[i]), variable=int(variable[i]),
                             rate=float(rates[i]), common=int(common[i]),
                             **{method: values[i] for method, values in scores.items()})
                        for i in range(family.length)
                    ))
                if split == "development":
                    dev_truth.extend(variable[common])
                    for method in METHODS:
                        dev[method].extend(scores[method][common])
                    continue
                for method in METHODS:
                    metrics = evaluate(variable, rates, scores[method], common, thresholds[method])
                    rows.append(dict(**meta, method=method, **metrics))
                if gap == "clean":
                    clean_scores, clean_common = scores, common
                else:
                    both = common & clean_common
                    for method in METHODS:
                        clean, masked = clean_scores[method], scores[method]
                        gap_pairs.append(dict(
                            **meta, method=method, paired_sites=int(both.sum()),
                            delta_spearman=spearman(masked[both], rates[both]) - spearman(clean[both], rates[both]),
                            delta_coverage=np.isfinite(masked).mean() - np.isfinite(clean).mean(),
                        ))
        if split == "development":
            thresholds = {m: fit_threshold(dev_truth, dev[m]) for m in METHODS}
    write_table(out / "thresholds.tsv", (dict(method=m, cutoff=v, development_sites=len(dev_truth))
                                         for m, v in thresholds.items()))
    write_table(out / "inputs.tsv", inputs)
    write_table(out / "families.tsv", rows)
    write_table(out / "summary.tsv", summarize(rows, ("layout", "gap", "method"), METRICS))
    write_table(out / "by_condition.tsv", summarize(rows, ("N", "L", "divergence", "layout", "gap", "method"), METRICS))
    write_table(out / "paired_methods.tsv", paired_effects(rows))
    write_table(out / "paired_gap_families.tsv", gap_pairs)
    write_table(out / "paired_gap_summary.tsv", summarize(gap_pairs, ("layout", "method"),
                                                         ("delta_spearman", "delta_coverage")))
    manifest = dict(upstream_commit=PIN, upstream_lock_sha256=digest(LOCK.read_bytes()),
                    seed=MASTER_SEED, development_replicates=dev_reps, test_replicates=test_reps,
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    clustalw="2.1", max_abs_reference_vs_batch=max_error,
                    threshold_split="development, blocks/clean only", positive_class="variable")
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True, help="pinned BMI_GROUP_PROJECT checkout root")
    parser.add_argument("--clustalw", default="clustalw2", help="ClustalW 2.1 executable")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--dev-reps", type=int, default=3)
    parser.add_argument("--test-reps", type=int, default=6)
    parser.add_argument("--save-sites", action="store_true", help="also export every input and per-site score")
    args = parser.parse_args()
    executable = shutil.which(args.clustalw)
    if not executable or args.out.exists() or min(args.dev_reps, args.test_reps) < 1:
        parser.error("Supply ClustalW 2.1, a new output directory and positive replicate counts.")
    scorer = Scorers(args.upstream, str(Path(executable).resolve()))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as scratch:
        results = Path(scratch) / "results"
        results.mkdir()
        run(results, scorer, args.dev_reps, args.test_reps, args.save_sites)
        results.rename(args.out)


if __name__ == "__main__":
    main()
