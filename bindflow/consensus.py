"""Consensus mutation extraction and mutant-combination enumeration."""

from __future__ import annotations

import itertools
import math
import re
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .errors import ConfigError
from .sequences import Mutation
from .structure import parse_target

_CODE_RE = re.compile(r"^([A-Z])([A-Za-z0-9])(-?\d+)([A-Z])$")


@dataclass(frozen=True)
class MutationKey:
    chain: str
    resseq: int
    icode: str
    wildtype: str
    mutant: str

    @property
    def site(self) -> Tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)

    @property
    def code(self) -> str:
        if self.icode:
            raise ConfigError(
                f"Insertion codes are not supported by FoldX/Rosetta mutation codes: "
                f"{self.wildtype}{self.chain}{self.resseq}{self.icode}{self.mutant}"
            )
        return f"{self.wildtype}{self.chain}{self.resseq}{self.mutant}"

    @property
    def label(self) -> str:
        return f"{self.wildtype}{self.chain}{self.resseq}{self.icode}{self.mutant}"


@dataclass
class ConsensusSite:
    id: str
    chain: str
    resseq: int
    icode: str
    wildtype: str
    mutant: str
    count: int
    frequency: float
    codes: List[str]
    chains: List[str]
    positions: List[Tuple[str, int, str]]
    symmetric: bool = False

    @property
    def label(self) -> str:
        return f"{self.wildtype}{self.chain}{self.resseq}{self.icode}{self.mutant}"

    @property
    def display(self) -> str:
        return " / ".join(self.codes) if self.symmetric else self.label


@dataclass
class Combination:
    mutant_id: int
    codes: List[str]
    mutations: List[Tuple[str, int, str, str, str]] = field(default_factory=list)

    @property
    def label(self) -> str:
        return ",".join(self.codes)

    @property
    def foldx_line(self) -> str:
        return ",".join(self.codes) + ";"

    @property
    def sites(self) -> List[Tuple[str, int, str]]:
        return [(m[0], m[1], m[2]) for m in self.mutations]

    def to_dict(self) -> Dict[str, object]:
        return {
            "mutant_id": self.mutant_id,
            "label": self.label,
            "codes": self.codes,
            "residues": [f"{c}{p}{i}" for c, p, i, _, _ in self.mutations],
        }


def count_mutations(mutation_sets: Sequence[Sequence[Mutation]]) -> Dict[MutationKey, int]:
    counts: Dict[MutationKey, int] = {}
    for mutations in mutation_sets:
        for mut in mutations:
            key = MutationKey(mut.chain, mut.resseq, mut.icode, mut.wildtype, mut.mutant)
            counts[key] = counts.get(key, 0) + 1
    return counts


def _best_per_site(counts: Dict[MutationKey, int]) -> Tuple[Dict[Tuple[str, int, str], MutationKey], List[str]]:
    by_site: Dict[Tuple[str, int, str], List[MutationKey]] = {}
    for key in counts:
        by_site.setdefault(key.site, []).append(key)
    best: Dict[Tuple[str, int, str], MutationKey] = {}
    warnings: List[str] = []
    for site, keys in by_site.items():
        chosen = max(keys, key=lambda k: counts[k])
        best[site] = chosen
        if len({k.mutant for k in keys}) > 1:
            warnings.append(
                f"Multiple substitutions at {chosen.chain}{chosen.resseq}; "
                f"keeping {chosen.label} (highest count)."
            )
    return best, warnings


def build_consensus_sites(
    mutation_sets: Sequence[Sequence[Mutation]],
    threshold: float = 0.5,
    min_count: int = 3,
    max_sites: int = 10,
    symmetry_pairs: Optional[Sequence[Sequence[str]]] = None,
    enforce_symmetry: bool = True,
) -> Tuple[List[ConsensusSite], List[str]]:
    """Aggregate per-design mutations into consensus sites.

    Symmetric sites are merged only when both chains carry the same substitution
    above threshold.  The pair frequency is the minimum of the two frequencies,
    a conservative choice that avoids inflating confidence.
    """
    warnings: List[str] = []
    total = len(mutation_sets)
    if total == 0:
        return [], ["No design sequences were provided."]
    counts = count_mutations(mutation_sets)
    best, conflict_warnings = _best_per_site(counts)
    warnings.extend(conflict_warnings)

    sites: List[ConsensusSite] = []
    used_positions: Set[Tuple[str, int, str]] = set()

    symmetry_pairs = list(symmetry_pairs or [])
    for pair_idx, pair in enumerate(symmetry_pairs):
        if len(pair) != 2:
            warnings.append(f"Symmetry pair {pair!r} does not contain two residues; skipped.")
            continue
        try:
            c1, p1, i1 = parse_target(pair[0])
            c2, p2, i2 = parse_target(pair[1])
        except ConfigError as exc:
            warnings.append(f"Symmetry pair {pair!r} could not be parsed: {exc}")
            continue
        k1 = best.get((c1, p1, i1))
        k2 = best.get((c2, p2, i2))
        used_positions.update({(c1, p1, i1), (c2, p2, i2)})
        if k1 is None or k2 is None or k1.mutant != k2.mutant:
            msg = (
                f"Symmetry pair {pair[0]}/{pair[1]} did not reach a common substitution "
                f"({getattr(k1, 'mutant', None)} vs {getattr(k2, 'mutant', None)}); "
                "site left unpaired."
            )
            warnings.append(msg)
            if enforce_symmetry:
                continue
        if k1 is None or k2 is None or k1.mutant != k2.mutant:
            continue
        n1, n2 = counts[k1], counts[k2]
        freq1, freq2 = n1 / total, n2 / total
        pair_count = min(n1, n2)
        pair_freq = min(freq1, freq2)
        if pair_freq < threshold or pair_count < min_count:
            warnings.append(
                f"Symmetry pair {pair[0]}/{pair[1]} frequency {pair_freq:.1%} "
                f"(count {pair_count}) is below threshold; dropped."
            )
            continue
        sites.append(
            ConsensusSite(
                id=f"sym{pair_idx + 1}",
                chain=c1,
                resseq=p1,
                icode=i1,
                wildtype=k1.wildtype,
                mutant=k1.mutant,
                count=pair_count,
                frequency=pair_freq,
                codes=[k1.code, k2.code],
                chains=[c1, c2],
                positions=[(c1, p1, i1), (c2, p2, i2)],
                symmetric=True,
            )
        )

    for site_key, key in best.items():
        if site_key in used_positions:
            continue
        count = counts[key]
        frequency = count / total
        if frequency < threshold or count < min_count:
            continue
        sites.append(
            ConsensusSite(
                id=f"site{len(sites) + 1}",
                chain=key.chain,
                resseq=key.resseq,
                icode=key.icode,
                wildtype=key.wildtype,
                mutant=key.mutant,
                count=count,
                frequency=frequency,
                codes=[key.code],
                chains=[key.chain],
                positions=[site_key],
                symmetric=False,
            )
        )

    sites.sort(key=lambda s: (-s.frequency, -s.count, s.chain, s.resseq))
    if len(sites) > max_sites:
        warnings.append(
            f"Found {len(sites)} consensus sites; keeping the top {max_sites}. "
            "Increase consensus.max_sites to keep more."
        )
        sites = sites[:max_sites]
    if not sites:
        warnings.append(
            f"No consensus mutation passed threshold={threshold:.0%}, min_count={min_count}. "
            "Consider a lower temperature, more batches or a lower threshold."
        )
    return sites, warnings


def _parse_code(code: str) -> Tuple[str, int, str, str, str]:
    m = _CODE_RE.match(code.strip())
    if not m:
        raise ConfigError(f"Invalid mutation code {code!r}; expected e.g. 'SA104G'")
    wildtype, chain, pos, mutant = m.groups()
    return chain, int(pos), "", wildtype, mutant


def combinations_from_custom(custom_mutants: Sequence[str]) -> List[Combination]:
    """Parse legacy custom strings such as ``'EA106D,EB106D;'``."""
    combos: List[Combination] = []
    for idx, raw in enumerate(custom_mutants, 1):
        line = str(raw).strip().rstrip(";")
        if not line:
            continue
        mutations = [_parse_code(code) for code in line.split(",") if code.strip()]
        combos.append(Combination(idx, [m[3] + m[0] + str(m[1]) + m[4] for m in mutations], mutations))
    if not combos:
        raise ConfigError("consensus.custom_mutants is enabled but empty")
    return combos


def generate_combinations(
    sites: Sequence[ConsensusSite],
    max_length: int = 3,
    max_mutants: int = 500,
    custom_mutants: Sequence[str] = (),
) -> Tuple[List[Combination], List[str]]:
    """Enumerate single, double, ... mutants up to ``max_length`` sites."""
    if custom_mutants:
        return combinations_from_custom(custom_mutants), ["Using user-provided custom_mutants; consensus combinations ignored."]
    if not sites:
        raise ConfigError("No consensus sites; cannot generate mutants.")
    max_length = min(max_length, len(sites))
    total = sum(math.comb(len(sites), r) for r in range(1, max_length + 1))
    if total > max_mutants:
        raise ConfigError(
            f"Combination explosion: {len(sites)} sites up to {max_length}-way gives "
            f"{total} mutants, above consensus.max_mutants={max_mutants}. "
            "Lower consensus.max_sites/max_combinations or raise max_mutants deliberately."
        )
    combos: List[Combination] = []
    warnings: List[str] = []
    for r in range(1, max_length + 1):
        for chosen in itertools.combinations(sites, r):
            codes: List[str] = []
            mutations: List[Tuple[str, int, str, str, str]] = []
            positions: Set[Tuple[str, int, str]] = set()
            skip = False
            for site in chosen:
                for code, pos in zip(site.codes, site.positions):
                    if pos in positions:
                        skip = True
                        break
                    positions.add(pos)
                    _, _, _, wt, mut = _parse_code(code)
                    mutations.append((pos[0], pos[1], pos[2], wt, mut))
                if skip:
                    break
                codes.extend(site.codes)
            if skip:
                continue
            combos.append(Combination(len(combos) + 1, codes, mutations))
    if not combos:
        raise ConfigError("No valid mutant combinations were generated.")
    return combos, warnings


def validate_combinations(combinations: Sequence[Combination], structure) -> List[str]:
    """Check every mutation against the input structure; return problems."""
    problems: List[str] = []
    for combo in combinations:
        for chain, pos, icode, wt, mut in combo.mutations:
            res = structure.residue_at(chain, pos, icode)
            if res is None:
                problems.append(f"{combo.label}: {chain}{pos}{icode} not found")
            elif res.one_letter != wt:
                problems.append(
                    f"{combo.label}: {chain}{pos}{icode} structure has "
                    f"{res.one_letter}, code says {wt}"
                )
    return problems
