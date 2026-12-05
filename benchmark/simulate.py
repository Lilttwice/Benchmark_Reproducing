"""Generate labelled, already aligned descendants and paired perturbations."""

from dataclasses import dataclass
from itertools import product

import numpy as np

ALPHABET = np.array(list("ACDEFGHIKLMNPQRSTVWY"))
DEPTHS = (12, 36)
LENGTHS = (72, 144)
DIVERGENCES = (0.20, 0.65)
MASTER_SEED = 418723


@dataclass(frozen=True)
class Family:
    split: str
    depth: int
    length: int
    divergence: float
    replicate: int

    @property
    def name(self):
        return f"{self.split}-n{self.depth}-l{self.length}-d{self.divergence:.2f}-r{self.replicate:02d}"


def families(split, replicates):
    if split not in ("development", "test") or replicates < 1:
        raise ValueError("Choose development or test and at least one replicate.")
    for depth, length, divergence, replicate in product(
        DEPTHS, LENGTHS, DIVERGENCES, range(1, replicates + 1)
    ):
        yield Family(split, depth, length, divergence, replicate)


def variants(family):
    """Shuffle whole columns together, so site content and truth stay paired."""
    key = [MASTER_SEED, int(family.split == "test"), family.depth, family.length,
           round(100 * family.divergence), family.replicate]
    rng = np.random.default_rng(key)
    length, depth = family.length, family.depth
    parent = rng.integers(0, 20, length)
    motif = np.repeat([0, 1, 0, 0, 1, 0], length // 6)
    variable = np.roll(motif, rng.integers(length)).astype(bool)
    rates = np.where(variable, rng.uniform(0.85, 1.65, length), rng.uniform(0.18, 0.65, length))
    probability = -np.expm1(-family.divergence * rates)
    mutate = rng.random((depth, length)) < probability
    # Draw a replacement uniformly from the other 19 residues.
    offsets = rng.integers(1, 20, (depth, length))
    clean = ALPHABET[(parent + mutate * offsets) % 20]
    # Add missing observations independently of mutation class or scorer.
    mask = rng.random(clean.shape) < 0.03
    band = (rng.integers(length) + np.arange(length // 5)) % length
    rows = rng.choice(depth, size=round(depth * 0.55), replace=False)
    mask[np.ix_(rows, band)] = True
    masked = np.where(mask, "-", clean)
    source = np.arange(length)
    permutation = rng.permutation(length)
    for layout, order in (("blocks", source), ("shuffled", permutation)):
        for gap, matrix in (("clean", clean), ("masked", masked)):
            yield layout, gap, order + 1, variable[order], rates[order], matrix[:, order]


def sequence_records(matrix):
    return {f"seq{i:03}": "".join(row) for i, row in enumerate(matrix, start=1)}
