"""Minimal, dependency-free PDB handling for BindFlow.

The original pipeline inferred chain letters from FASTA order, which silently
mis-labels every structure whose chains are not A, B, C, ...  This module reads
the actual chain IDs, residue numbers and insertion codes from the structure,
and provides the validation helpers used before any external engine runs.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .errors import ConfigError

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O", "HSD": "H", "HSE": "H",
    "HSP": "H", "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E",
    "LYN": "K",
}

WATER_RESNAMES = {"HOH", "WAT", "DOD", "H2O"}


def three_to_one(resname: str) -> str:
    return THREE_TO_ONE.get(resname.upper().strip(), "X")


@dataclass(frozen=True)
class Residue:
    chain: str
    resseq: int
    icode: str
    resname: str

    @property
    def one_letter(self) -> str:
        return three_to_one(self.resname)

    @property
    def label(self) -> str:
        return f"{self.chain}{self.resseq}{self.icode}".strip()


@dataclass(frozen=True)
class Target:
    chain: str
    resseq: int
    icode: str
    wildtype: str

    @property
    def label(self) -> str:
        return f"{self.chain}{self.resseq}{self.icode}"

    @property
    def key(self) -> Tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)


@dataclass
class Structure:
    path: Path
    chains: List[str]
    residues: Dict[str, List[Residue]]
    het: List[Residue]

    # ------------------------------------------------------------------
    @classmethod
    def from_pdb(cls, path: str | Path) -> "Structure":
        path = Path(path)
        if not path.exists():
            raise ConfigError(f"Structure file not found: {path}")
        chains: List[str] = []
        residues: Dict[str, List[Residue]] = {}
        seen: Dict[str, Set[Tuple[int, str]]] = {}
        het: List[Residue] = []
        het_seen: Set[Tuple[str, int, str, str]] = set()
        seen_model = False

        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("MODEL"):
                    if seen_model:
                        break
                    seen_model = True
                    continue
                if line.startswith("ENDMDL"):
                    break
                record = line[0:6]
                if record not in ("ATOM  ", "HETATM"):
                    continue
                if len(line) < 27:
                    continue
                altloc = line[16]
                if altloc not in (" ", "A", ""):
                    continue
                chain = line[21]
                try:
                    resseq = int(line[22:26])
                except ValueError:
                    continue
                icode = line[26].strip()
                resname = line[17:20].strip()
                if record == "ATOM  ":
                    if chain not in residues:
                        chains.append(chain)
                        residues[chain] = []
                        seen[chain] = set()
                    key = (resseq, icode)
                    if key not in seen[chain]:
                        seen[chain].add(key)
                        residues[chain].append(Residue(chain, resseq, icode, resname))
                else:
                    key = (chain, resseq, icode, resname)
                    if key not in het_seen:
                        het_seen.add(key)
                        het.append(Residue(chain, resseq, icode, resname))

        if not chains:
            raise ConfigError(f"No ATOM records found in {path}")
        return cls(path=path, chains=chains, residues=residues, het=het)

    # ------------------------------------------------------------------
    def sequence(self, chain: str) -> str:
        if chain not in self.residues:
            raise ConfigError(f"Chain {chain!r} not found; available chains: {self.chains}")
        return "".join(res.one_letter for res in self.residues[chain])

    def sequences(self) -> Dict[str, str]:
        return {chain: self.sequence(chain) for chain in self.chains}

    def residue_at(self, chain: str, resseq: int, icode: str = "") -> Optional[Residue]:
        for res in self.residues.get(chain, []):
            if res.resseq == resseq and res.icode == icode:
                return res
        return None

    @property
    def het_resnames(self) -> Set[str]:
        return {res.resname for res in self.het if res.resname not in WATER_RESNAMES}

    @property
    def has_het(self) -> bool:
        return bool(self.het_resnames)

    def describe(self) -> str:
        parts = []
        for chain in self.chains:
            parts.append(f"{chain}({len(self.residues[chain])} res)")
        het = ",".join(sorted(self.het_resnames)) or "none"
        return f"chains: {' '.join(parts)}; hetero: {het}"


# ----------------------------------------------------------------------
# target parsing / validation
# ----------------------------------------------------------------------
_TARGET_RE = re.compile(r"^([A-Za-z0-9])(-?\d+)([A-Za-z]?)$")
_TARGET_COLON_RE = re.compile(r"^([^:\s]+):(-?\d+)([A-Za-z]?)$")


def parse_target(text: str) -> Tuple[str, int, str]:
    """Parse 'C2', 'A105A' or 'C:2' into (chain, resseq, icode)."""
    text = str(text).strip()
    m = _TARGET_COLON_RE.match(text) or _TARGET_RE.match(text)
    if not m:
        raise ConfigError(f"Invalid target residue {text!r}; expected forms like 'C2' or 'C:2'")
    chain, pos, icode = m.groups()
    return chain, int(pos), (icode or "")


def resolve_targets(structure: Structure, targets: Sequence[str]) -> List[Target]:
    """Resolve user targets against the structure and verify the wild-type residue."""
    out: List[Target] = []
    errors: List[str] = []
    seen: Set[Tuple[str, int, str]] = set()
    for text in targets:
        chain, pos, icode = parse_target(text)
        if chain not in structure.chains:
            errors.append(f"target {text!r}: chain {chain!r} not in structure (chains: {structure.chains})")
            continue
        res = structure.residue_at(chain, pos, icode)
        if res is None:
            errors.append(f"target {text!r}: residue not found in chain {chain}")
            continue
        if res.one_letter == "X":
            errors.append(f"target {text!r}: non-standard residue {res.resname}")
            continue
        key = (chain, pos, icode)
        if key in seen:
            errors.append(f"target {text!r}: duplicated")
            continue
        seen.add(key)
        out.append(Target(chain, pos, icode, res.one_letter))
    if errors:
        raise ConfigError("Target residue validation failed:\n  - " + "\n  - ".join(errors))
    return out


def het_resnames_from_pdb(path: Path) -> Set[str]:
    """Read HETATM residue names from a (possibly ligand-only) PDB file."""
    names: Set[str] = set()
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("HETATM") and len(line) >= 20:
                name = line[17:20].strip().upper()
                if name and name not in WATER_RESNAMES:
                    names.add(name)
    return names


def find_ligand_resnames(structure: Structure, ligand_pdb: Optional[Path] = None) -> Set[str]:
    """Hetero residue names that should be treated as the ligand."""
    names = set(structure.het_resnames)
    if ligand_pdb and Path(ligand_pdb).exists():
        ligand_names = het_resnames_from_pdb(Path(ligand_pdb))
        if ligand_names:
            # Prefer the names present in both files; otherwise trust the ligand file.
            names = (names & ligand_names) or ligand_names
    return names


# ----------------------------------------------------------------------
# PDB surgery
# ----------------------------------------------------------------------
def strip_hetatm(
    input_pdb: Path,
    output_pdb: Path,
    remove_resnames: Optional[Iterable[str]] = None,
    remove_all: bool = True,
    keep_resnames: Optional[Iterable[str]] = None,
) -> Path:
    """Write a receptor-only PDB, removing waters and (optionally) all HETATM."""
    remove = {r.upper() for r in (remove_resnames or [])}
    keep = {r.upper() for r in (keep_resnames or [])}
    output_pdb = Path(output_pdb)
    output_pdb.parent.mkdir(parents=True, exist_ok=True)
    with open(input_pdb, "r", encoding="utf-8", errors="replace") as fin, \
            open(output_pdb, "w", encoding="utf-8") as fout:
        for line in fin:
            record = line[0:6]
            if record == "ATOM  ":
                fout.write(line)
            elif record == "HETATM" and not remove_all:
                resname = line[17:20].strip().upper()
                if resname in WATER_RESNAMES:
                    continue
                if resname in keep or (remove and resname not in remove):
                    fout.write(line)
        fout.write("END\n")
    return output_pdb


def extract_residues(
    input_pdb: Path,
    output_pdb: Path,
    residues: Iterable[Tuple[str, int, str]],
    extra_res_fa: Optional[Path] = None,
) -> Path:
    """Write a small PDB containing selected residues (for smina --flex)."""
    wanted = {(c, p, i) for c, p, i in residues}
    output_pdb = Path(output_pdb)
    output_pdb.parent.mkdir(parents=True, exist_ok=True)
    with open(input_pdb, "r", encoding="utf-8", errors="replace") as fin, \
            open(output_pdb, "w", encoding="utf-8") as fout:
        for line in fin:
            if line[0:6] not in ("ATOM  ", "HETATM"):
                continue
            if len(line) < 27:
                continue
            chain = line[21]
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26].strip()
            if (chain, resseq, icode) in wanted:
                fout.write(line)
        fout.write("END\n")
    return output_pdb


def count_hydrogens(pdb_path: Path) -> int:
    count = 0
    with open(pdb_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line[0:6] not in ("ATOM  ", "HETATM"):
                continue
            name = line[12:16].strip()
            element = line[76:78].strip() if len(line) >= 78 else ""
            if element.upper() == "H" or (not element and name[:1].upper() == "H"):
                count += 1
    return count


def element_of(line: str) -> str:
    if len(line) >= 78 and line[76:78].strip():
        return line[76:78].strip().upper()
    name = line[12:16].strip()
    return name[:1].upper()


def mutations_applied(
    mutant_pdb: Path,
    mutations: Iterable[Tuple[str, int, str, str, str]],
) -> List[str]:
    """Return human-readable failures for mutations that are not present.

    Each mutation tuple is (chain, resseq, icode, wild_type, new_type).
    """
    structure = Structure.from_pdb(mutant_pdb)
    failures: List[str] = []
    for chain, pos, icode, wt, new in mutations:
        res = structure.residue_at(chain, pos, icode)
        if res is None:
            failures.append(f"{chain}{pos}{icode}: residue missing")
        elif res.one_letter != new:
            failures.append(
                f"{chain}{pos}{icode}: expected {new}, found {res.one_letter} ({res.resname})"
            )
    return failures
