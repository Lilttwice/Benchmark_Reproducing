"""Adapters to the team's frozen scorers and the ClustalW 2.1 executable."""

import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

PIN = "8091e19394419b258ec585509b2ad9231ec6eab4"
LOCK = Path(__file__).with_name("scorers.lock.json")
SETTINGS = "benchmark/results/scaw_revision/parameters.json"
METHODS = ("Shannon", "BLOSUM62-SOP", "JSD", "ClustalW", "RVNE", "SCAW-RVNE")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fasta(records):
    return "".join(f">{identifier}\n{sequence}\n" for identifier, sequence in records.items())


def read_consensus(text, records):
    """Read four ordered CLUSTAL symbols, preserving blank and trailing columns."""
    lines = text.splitlines()
    pieces = {name: [] for name in records}
    levels = {"*": 0, ":": 1, ".": 2, " ": 3}
    scores = []
    index = 0
    while index < len(lines):
        line = lines[index]
        if line.split()[:1] != [next(iter(records))]:
            index += 1
            continue
        for name in records:
            match = re.fullmatch(r"(\S+)\s+([A-Z-]+)\s*", lines[index])
            if not match or match[1] != name:
                raise ValueError("Unexpected ClustalW sequence order or alignment block.")
            pieces[name].append(match[2])
            index += 1
        start, end = match.span(2)
        if index >= len(lines):
            raise ValueError("Missing ClustalW consensus line.")
        symbols = lines[index].ljust(end)[start:end]
        scores.extend(levels[symbol] for symbol in symbols)
        index += 1
    if any("".join(pieces[name]) != seq for name, seq in records.items()):
        raise ValueError("ClustalW conversion changed alignment coordinates.")
    if len(scores) != len(next(iter(records.values()))):
        raise ValueError("ClustalW consensus length differs from input.")
    return np.asarray(scores, dtype=float)


def score_clustal(records, executable):
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        (directory / "input.fa").write_text(fasta(records))
        output = subprocess.run(
            [executable, "-INFILE=input.fa", "-CONVERT", "-TYPE=PROTEIN",
             "-OUTPUT=CLUSTAL", "-OUTFILE=output.aln"],
            cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, timeout=60, check=True,
        )
        if not re.search(r"CLUSTAL 2\.1\s", output.stdout):
            raise ValueError("Use the ClustalW 2.1 executable to reproduce the comparison.")
        return read_consensus((directory / "output.aln").read_text(), records)


class Scorers:
    def __init__(self, upstream, clustal):
        code = upstream.resolve() / "code"
        for name, expected in json.loads(LOCK.read_text()).items():
            if digest((code / name).read_bytes()) != expected:
                raise ValueError(f"Unexpected upstream file {name}. Use commit {PIN}.")
        sys.path.insert(0, str(code))
        from rvne.src.msa_conservation.scoring.rvne import RVNEParameters
        from scaw_rvne.scaw import context_from_settings

        settings = json.loads((code / SETTINGS).read_text())
        self.params = RVNEParameters(**settings["rvne"])
        self.context = context_from_settings(settings["context"])
        self.clustal = clustal

    def score(self, records):
        from baseline.src.msa_conservation.msa import Alignment, henikoff_weights
        from baseline.src.msa_conservation.scoring.baseline import score_alignment
        from rvne.src.msa_conservation.msa import Alignment as RVNEAlignment
        from rvne.src.msa_conservation.scoring.rvne import score_reference, site_profiles
        from scaw_rvne.rvne_optimized import score_optimized
        from scaw_rvne.scaw import contextual_scores

        ids, sequences = tuple(records), tuple(records.values())
        alignment = Alignment(ids, sequences)
        baseline = list(score_alignment(alignment, weights=henikoff_weights(alignment),
                                        reference_baselines=True))
        sites = site_profiles(RVNEAlignment(ids, sequences), max_gap=0.30)
        reference = score_reference(sites, self.params)
        optimized = score_optimized(sites, self.params)
        np.testing.assert_allclose(reference, optimized, rtol=1e-10, atol=1e-12, equal_nan=True)
        error = np.max(np.abs(reference[sites.valid] - optimized[sites.valid]), initial=0.)
        context = contextual_scores(optimized, sites.coverage, "scaw", self.context)
        return {
            "Shannon": np.asarray([s.entropy_variability for s in baseline], dtype=float),
            "BLOSUM62-SOP": np.asarray([s.blosum62_sop_variability for s in baseline], dtype=float),
            "JSD": np.asarray([s.jsd_variability for s in baseline], dtype=float),
            "ClustalW": score_clustal(records, self.clustal),
            "RVNE": -(reference * sites.coverage),
            "SCAW-RVNE": -context.scores,
        }, float(error)
