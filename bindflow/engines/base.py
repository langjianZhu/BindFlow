"""Common engine data structures and helpers."""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from ..config import Config
from ..consensus import Combination
from ..structure import Structure


@dataclass
class RawScore:
    engine: str
    mutant_id: int
    run_id: int
    score: Optional[float]
    status: str = "ok"
    detail: str = ""
    seed: Optional[int] = None
    pdb: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class EngineOutput:
    raw: List[RawScore] = field(default_factory=list)
    wt: List[RawScore] = field(default_factory=list)
    failures: List[Dict[str, Any]] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)


class Engine:
    name = "base"

    def __init__(
        self,
        cfg: Config,
        run_dir: Path,
        structure: Structure,
        logger: logging.Logger,
        dry_run: bool = False,
    ):
        self.cfg = cfg
        self.run_dir = Path(run_dir)
        self.structure = structure
        self.logger = logger
        self.dry_run = dry_run
        self.work_dir = self.run_dir / "02_scoring" / self.name
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.log_dir = self.run_dir / "logs"
        self.log_dir.mkdir(parents=True, exist_ok=True)

    def run(self, combinations: Sequence[Combination]) -> EngineOutput:  # pragma: no cover
        raise NotImplementedError
