"""Subprocess helpers with durable logs and useful error messages."""

from __future__ import annotations

import os
import shlex
import subprocess
from pathlib import Path
from typing import Dict, Optional, Sequence

from ..errors import ExternalToolError


def _tail(text: str, limit: int = 4000) -> str:
    text = (text or "").strip()
    return text if len(text) <= limit else "..." + text[-limit:]


def run_command(
    cmd: Sequence[str],
    cwd: Path,
    log_path: Path,
    env: Optional[Dict[str, str]] = None,
    timeout: Optional[float] = None,
    check: bool = True,
) -> subprocess.CompletedProcess:
    """Run a command, append both streams to a log, and raise on failure."""
    cwd = Path(cwd)
    cwd.mkdir(parents=True, exist_ok=True)
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    display = " ".join(shlex.quote(str(x)) for x in cmd)
    full_env = os.environ.copy()
    if env:
        full_env.update(env)
    try:
        result = subprocess.run(
            [str(x) for x in cmd],
            cwd=str(cwd),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=full_env,
            timeout=timeout,
        )
    except FileNotFoundError as exc:
        raise ExternalToolError(f"Executable not found: {cmd[0]} ({display})") from exc
    except subprocess.TimeoutExpired as exc:
        raise ExternalToolError(f"Command timed out after {timeout}s: {display}") from exc
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(f"\n$ {display}\n[cwd] {cwd}\n[returncode] {result.returncode}\n")
        if result.stdout:
            fh.write("--- stdout ---\n" + result.stdout.strip() + "\n")
        if result.stderr:
            fh.write("--- stderr ---\n" + result.stderr.strip() + "\n")
    if check and result.returncode != 0:
        raise ExternalToolError(
            f"Command failed ({result.returncode}): {display}\n"
            f"{_tail(result.stderr or result.stdout)}\n"
            f"Full log: {log_path}"
        )
    return result


def ensure_executable(path: Optional[Path], label: str) -> Path:
    if path is None:
        raise ExternalToolError(f"{label} is not configured")
    p = Path(path)
    if not p.exists():
        raise ExternalToolError(f"{label} not found: {p}")
    if p.is_file() and not os.access(p, os.X_OK):
        raise ExternalToolError(f"{label} is not executable: {p}")
    return p
