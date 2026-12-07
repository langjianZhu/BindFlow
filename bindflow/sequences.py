"""LigandMPNN FASTA parsing and mutation extraction.

Two corrections relative to the original implementation:

1. Chain letters come from the structure, not from the FASTA record order.
2. Positions are PDB residue numbers, not Python's ``j + 1``.  This matters for
   structures with insertion codes, non-1 numbering or chain gaps.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .errors import ConfigError
from .structure import Residue, Structure


@dataclass(frozen=True)
class Mutation:
    chain: str
    resseq: int
    icode: str
    wildtype: str
    mutant: str

    @property
    def label(self) -> str:
        return f"{self.wildtype}{self.chain}{self.resseq}{self.icode}{self.mutant}"

    @property
    def site(self) -> Tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)

    def foldx_code(self) -> str:
        # FoldX does not support insertion codes; callers validate this first.
        if self.icode:
            raise ConfigError(
                f"FoldX cannot express insertion code in {self.label}; "
                "choose a different target or edit the mutation list manually."
            )
        return f"{self.wildtype}{self.chain}{self.resseq}{self.mutant}"

    def to_tuple(self) -> Tuple[str, int, str, str, str]:
        return (self.chain, self.resseq, self.icode, self.wildtype, self.mutant)


@dataclass
class DesignRecord:
    header: str
    sequence: str
    fields: Dict[str, str] = field(default_factory=dict)
    chains: List[str] = field(default_factory=list)
    record_id: Optional[str] = None
    overall_confidence: Optional[float] = None
    ligand_confidence: Optional[float] = None

    @property
    def is_wildtype(self) -> bool:
        return self.record_id is None

    def confidence(self, rank_by: str) -> float:
        if rank_by == "ligand_confidence" and self.ligand_confidence is not None:
            return self.ligand_confidence
        if self.overall_confidence is not None:
            return self.overall_confidence
        return 0.0


def _parse_header(header: str) -> Dict[str, str]:
    text = header.lstrip(">").strip()
    fields: Dict[str, str] = {}
    for part in text.split(","):
        if "=" in part:
            key, value = part.split("=", 1)
            fields[key.strip()] = value.strip()
    return fields


def _to_float(value: Optional[str]) -> Optional[float]:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def read_fasta(path: str | Path) -> List[DesignRecord]:
    """Read a (possibly multi-line) FASTA file produced by LigandMPNN."""
    path = Path(path)
    if not path.exists():
        raise ConfigError(f"FASTA file not found: {path}")
    records: List[DesignRecord] = []
    header: Optional[str] = None
    chunks: List[str] = []

    def flush() -> None:
        nonlocal header, chunks
        if header is None:
            return
        sequence = "".join(chunks).replace(" ", "").strip()
        if not sequence:
            header, chunks = None, []
            return
        fields = _parse_header(header)
        record_id = fields.get("id")
        chains = sequence.split(":")
        rec = DesignRecord(
            header=header,
            sequence=sequence,
            fields=fields,
            chains=chains,
            record_id=record_id,
            overall_confidence=_to_float(fields.get("overall_confidence")),
            ligand_confidence=_to_float(fields.get("ligand_confidence")),
        )
        records.append(rec)
        header, chunks = None, []

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line
            else:
                chunks.append(line)
    flush()
    if not records:
        raise ConfigError(f"No FASTA records in {path}")
    return records


def find_mpnn_fasta(seqs_dir: Path) -> Path:
    """Return the newest .fa/.fasta in a LigandMPNN ``seqs`` directory."""
    candidates = [p for p in Path(seqs_dir).glob("*") if p.suffix.lower() in (".fa", ".fasta", ".fas")]
    if not candidates:
        raise ConfigError(f"No FASTA output found under {seqs_dir}")
    return max(candidates, key=lambda p: p.stat().st_mtime)


def validate_chain_mapping(records: Sequence[DesignRecord], structure: Structure) -> None:
    """Verify that FASTA chains can be paired with structure chains unambiguously."""
    expected = structure.chains
    for rec in records:
        if len(rec.chains) != len(expected):
            raise ConfigError(
                f"FASTA record {rec.record_id or 'WT'} has {len(rec.chains)} chains, "
                f"but the structure has {len(expected)} ({expected}). "
                "Check that LigandMPNN wrote every chain and that no non-standard "
                "residues were dropped."
            )
        for idx, chain in enumerate(expected):
            n_res = len(structure.residues[chain])
            if len(rec.chains[idx]) != n_res:
                raise ConfigError(
                    f"Chain {chain}: FASTA length {len(rec.chains[idx])} != structure "
                    f"length {n_res}. BindFlow maps sequence positions to PDB residue "
                    "numbers and refuses to guess when lengths differ."
                )


def wildtype_chains(structure: Structure) -> List[str]:
    return [structure.sequence(chain) for chain in structure.chains]


def extract_mutations(
    wt_chains: Sequence[str],
    mut_chains: Sequence[str],
    chain_order: Sequence[str],
    structure: Structure,
) -> List[Mutation]:
    """Compare two chain sequences and return mutations anchored to PDB numbering."""
    if len(wt_chains) != len(mut_chains):
        raise ConfigError(
            f"WT has {len(wt_chains)} chains but design has {len(mut_chains)}"
        )
    mutations: List[Mutation] = []
    for idx, (wt, mut) in enumerate(zip(wt_chains, mut_chains)):
        chain = chain_order[idx]
        residues: List[Residue] = structure.residues[chain]
        if len(wt) != len(mut):
            raise ConfigError(
                f"Chain {chain}: WT length {len(wt)} != design length {len(mut)}"
            )
        if len(wt) != len(residues):
            raise ConfigError(
                f"Chain {chain}: sequence length {len(wt)} != structure residues {len(residues)}"
            )
        for j, (wt_aa, mut_aa) in enumerate(zip(wt, mut)):
            if mut_aa == "-":
                continue
            if wt_aa != mut_aa:
                res = residues[j]
                mutations.append(
                    Mutation(
                        chain=chain,
                        resseq=res.resseq,
                        icode=res.icode,
                        wildtype=wt_aa,
                        mutant=mut_aa,
                    )
                )
    return mutations


def parse_designs(
    fasta_path: Path,
    structure: Structure,
    rank_by: str = "ligand_confidence",
) -> Tuple[List[DesignRecord], List[DesignRecord], List[List[Mutation]]]:
    """Return (mutants, WT records, per-mutant mutation lists)."""
    records = read_fasta(fasta_path)
    validate_chain_mapping(records, structure)
    wt_chains = wildtype_chains(structure)
    mutants: List[DesignRecord] = []
    wt_records: List[DesignRecord] = []
    mutation_sets: List[List[Mutation]] = []
    for rec in records:
        if rec.record_id is None:
            wt_records.append(rec)
            # The WT record is useful as a self-check but not as a design.
            mismatches = [
                f"{chain}:{a}!={b}"
                for chain, a, b in zip(structure.chains, rec.chains, wt_chains)
                if a != b
            ]
            if mismatches:
                raise ConfigError(
                    "The WT FASTA record does not match the input structure "
                    f"({', '.join(mismatches)}). Check chain order and numbering."
                )
            continue
        mutants.append(rec)
        mutation_sets.append(extract_mutations(wt_chains, rec.chains, structure.chains, structure))
    if not mutants:
        raise ConfigError(f"No design records (id=...) found in {fasta_path}")
    # Sort by confidence, highest first; ties keep file order.
    order = sorted(range(len(mutants)), key=lambda i: mutants[i].confidence(rank_by), reverse=True)
    mutants = [mutants[i] for i in order]
    mutation_sets = [mutation_sets[i] for i in order]
    return mutants, wt_records, mutation_sets
