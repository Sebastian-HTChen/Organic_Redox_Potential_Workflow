"""ORCA 6 execution, input generation, parsing, and resumable stage checkpoints."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

from .config import ProjectConfig
from .errors import ConfigurationError, RedoxCalcError, StructureError
from .molecule import parse_xyz
from .process_control import ProcessCleanupError, run_process_tree
from .units import HARTREE_TO_KJ_PER_MOL

_VERSION_PATTERN = re.compile(r"Program Version\s+(\d+)\.(\d+)\.(\d+)", re.IGNORECASE)
_ENERGY_PATTERN = re.compile(r"FINAL SINGLE POINT ENERGY\s+([-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?)")
_FREQUENCY_PATTERN = re.compile(
    r"^\s*\d+\s*:\s*([-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?)\s*(?:cm\*\*-1|cm\^-1)?",
    re.MULTILINE | re.IGNORECASE,
)
_PARSER_SCHEMA_VERSION = "3"


class ORCAError(RedoxCalcError):
    """ORCA discovery, execution, or output validation failure."""


@dataclass(frozen=True)
class ORCAResult:
    stage: str
    output_file: str
    normal_termination: bool
    scf_converged: bool
    optimization_converged: bool | None
    final_energy_hartree: float
    frequencies_cm1: tuple[float, ...] = ()
    final_gibbs_free_energy_hartree: float | None = None
    thermal_correction_gibbs_hartree: float | None = None
    imaginary_frequencies_cm1: tuple[float, ...] = ()
    warning: str | None = None


def detect_orca(configured: Path | str | None = None) -> Path:
    """Resolve an executable from YAML, ORCA_EXE, PATH, or ORCA_DIR."""
    candidates: list[str | Path] = []
    if configured:
        candidates.append(configured)
    if os.environ.get("ORCA_EXE"):
        candidates.append(os.environ["ORCA_EXE"])
    for name in ("orca", "orca.exe"):
        located = shutil.which(name)
        if located:
            candidates.append(located)
    if os.environ.get("ORCA_DIR"):
        candidates.extend((Path(os.environ["ORCA_DIR"]) / "orca.exe", Path(os.environ["ORCA_DIR"]) / "orca"))
    for candidate in candidates:
        candidate_path = Path(candidate).expanduser()
        if candidate_path.is_file():
            return candidate_path.resolve()
        located = shutil.which(str(candidate))
        if located:
            return Path(located).resolve()
    raise ORCAError(
        "ORCA executable was not found. Set orca.executable in YAML, ORCA_EXE, ORCA_DIR, or PATH."
    )


def check_orca_version(
    executable: Path | str,
    minimum_version: str = "6.0.0",
    supported_majors: tuple[int, ...] = (6,),
    exact_version: str | None = None,
) -> str:
    """Probe the ORCA banner and reject unsupported versions.

    The default (6.x only) is the Windows/local backend. The PBS backend passes
    ``supported_majors=(5,)`` and ``exact_version="5.0.2"``.
    """
    exe = Path(executable)
    # ORCA prints its version banner before processing the supplied pseudo-argument.
    # Some releases return nonzero for --version, so the banner is the version source.
    try:
        completed = subprocess.run(
            [str(exe), "--version"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=20,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ORCAError(f"Could not query ORCA version from {exe}: {exc}") from exc
    banner = completed.stdout + "\n" + completed.stderr
    match = _VERSION_PATTERN.search(banner)
    if not match:
        raise ORCAError(f"Could not identify an ORCA version from {exe} output")
    version = tuple(int(part) for part in match.groups())
    try:
        minimum = tuple(int(part) for part in minimum_version.split("."))
        minimum = (minimum + (0, 0, 0))[:3]
    except ValueError as exc:
        raise ConfigurationError(f"Invalid orca.minimum_version {minimum_version!r}") from exc
    found = ".".join(map(str, version))
    if version[0] not in supported_majors:
        majors = "/".join(f"{m}.x" for m in supported_majors)
        raise ORCAError(f"ORCA {found} found; this workflow supports ORCA {majors} only")
    if exact_version is not None and found != exact_version:
        raise ORCAError(f"ORCA {found} found; this backend requires exactly ORCA {exact_version}")
    if version < minimum:
        raise ORCAError(
            f"ORCA {'.'.join(map(str, version))} is older than configured minimum {minimum_version}"
        )
    return ".".join(map(str, version))


def _route_functional(functional: str) -> str:
    """Translate a configured PBE0-D4-style label to ORCA route keywords."""
    cleaned = functional.strip()
    match = re.fullmatch(r"(.+?)-D4", cleaned, re.IGNORECASE)
    if match:
        return f"{match.group(1)} D4"
    if re.search(r"\sD4(?:\s|$)", cleaned, re.IGNORECASE):
        return cleaned
    raise ConfigurationError(
        f"Functional {functional!r} must explicitly request D4 (for example PBE0-D4) in Phase 2"
    )


def render_input(
    *,
    stage: str,
    config: ProjectConfig,
    charge: int,
    multiplicity: int,
    geometry_file: Path,
    nprocs: int,
    solvation_syntax: str = "keyword",
    frequency_keyword: str = "Freq",
) -> str:
    """Create a portable ORCA input using a named geometry file.

    ``solvation_syntax="keyword"`` writes ``SMD(solvent)`` on the route line (ORCA 6,
    unchanged default). ``"cpcm_block"`` writes ``CPCM(solvent)`` plus a ``%cpcm`` block
    with ``smd true`` and ``SMDsolvent "..."``, the documented ORCA 5.0 syntax.
    ``frequency_keyword`` is ``Freq`` (analytical Hessian, default) or ``NumFreq``.
    """
    if frequency_keyword not in ("Freq", "NumFreq"):
        raise ValueError(f"Unknown frequency keyword {frequency_keyword!r}")
    if stage == "opt_freq":
        method = config.methods.optimization_frequency
        tasks = f"Opt {frequency_keyword}"
    elif stage == "single_point":
        method = config.methods.single_point
        tasks = "SP"
    else:
        raise ValueError(f"Unknown ORCA stage: {stage}")
    solvent = config.conditions.solvent.strip()
    if not re.fullmatch(r"[A-Za-z0-9 _+().-]+", solvent):
        raise ConfigurationError(f"Unsupported characters in ORCA solvent name: {solvent!r}")
    if solvation_syntax == "keyword":
        solvation_route = f"SMD({solvent})"
    elif solvation_syntax == "cpcm_block":
        solvation_route = f"CPCM({solvent})"
    else:
        raise ValueError(f"Unknown solvation syntax {solvation_syntax!r}")
    route = " ".join(
        (_route_functional(method.functional), method.basis_set, "TightSCF", tasks, solvation_route)
    )
    lines = [
        f"! {route}",
        f"%pal nprocs {nprocs} end",
        f"%maxcore {config.resources.max_memory_mb_per_process}",
    ]
    if solvation_syntax == "cpcm_block":
        lines.extend(("%cpcm", "  smd true", f'  SMDsolvent "{solvent}"', "end"))
    if stage == "opt_freq":
        lines.append(f"%freq Temp {config.conditions.temperature_K:.8g} end")
    # ORCA 6.1 expects the xyzfile token without shell-style quotes.
    lines.extend((f"* xyzfile {charge} {multiplicity} {geometry_file.name}", ""))
    return "\n".join(lines)


def parse_output(path: Path | str, *, stage: str, reference_energy_hartree: float | None = None) -> ORCAResult:
    """Parse and validate a completed ORCA output; file presence alone is insufficient."""
    output_path = Path(path)
    try:
        text = output_path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise ORCAError(f"Cannot read ORCA output {output_path}: {exc}") from exc
    upper = text.upper()
    normal = "****ORCA TERMINATED NORMALLY****" in upper
    if any(marker in upper for marker in ("SCF NOT CONVERGED", "SCF DID NOT CONVERGE", "ORCA TERMINATED ABNORMALLY")):
        raise ORCAError(f"ORCA reported a failed calculation in {output_path}")
    energies = _ENERGY_PATTERN.findall(text)
    if not normal:
        raise ORCAError(f"ORCA output has no normal-termination marker: {output_path}")
    if not energies:
        raise ORCAError(f"ORCA output has no FINAL SINGLE POINT ENERGY: {output_path}")
    if "SCF CONVERGED" not in upper:
        raise ORCAError(f"ORCA output has no SCF convergence confirmation: {output_path}")
    energy = float(energies[-1])
    opt_converged: bool | None = None
    if stage == "opt_freq":
        opt_converged = "THE OPTIMIZATION HAS CONVERGED" in upper
        if not opt_converged:
            raise ORCAError(f"ORCA geometry optimization did not report convergence: {output_path}")

    frequencies: tuple[float, ...] = ()
    gibbs: float | None = None
    correction: float | None = None
    imaginary: tuple[float, ...] = ()
    warning = None
    if stage == "opt_freq":
        frequency_match = re.search(r"^\s*VIBRATIONAL FREQUENCIES\s*$", text, re.MULTILINE | re.IGNORECASE)
        if not frequency_match:
            raise ORCAError(f"ORCA frequency section is missing: {output_path}")
        following_section = re.search(
            r"^\s*(?:NORMAL MODES|IR SPECTRUM|THERMOCHEMISTRY(?:\s|$))",
            text[frequency_match.end() :],
            re.MULTILINE | re.IGNORECASE,
        )
        frequency_end = (
            frequency_match.end() + following_section.start()
            if following_section
            else len(text)
        )
        freq_text = text[frequency_match.end() : frequency_end]
        values = tuple(float(value) for value in _FREQUENCY_PATTERN.findall(freq_text))
        if not values:
            raise ORCAError(f"No vibrational frequencies could be parsed from {output_path}")
        frequencies = values
        imaginary = tuple(value for value in values if value < -20.0)
        if imaginary:
            warning = (
                f"{len(imaginary)} significant imaginary frequency/frequencies found; "
                "inspect the optimized geometry and Hessian before interpretation"
            )
        gibbs_matches = re.findall(
            r"(?:Final\s+)?Gibbs free energy[^\r\n]*?([-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?)\s*(?:Eh|a\.u\.)?",
            text,
            flags=re.IGNORECASE,
        )
        if not gibbs_matches:
            raise ORCAError(f"Thermochemical Gibbs free energy is missing from {output_path}")
        gibbs = float(gibbs_matches[-1])
        if reference_energy_hartree is None:
            raise ValueError("reference_energy_hartree is required for opt_freq thermochemistry")
        correction = gibbs - reference_energy_hartree
    return ORCAResult(
        stage=stage,
        output_file=str(output_path),
        normal_termination=normal,
        scf_converged=True,
        optimization_converged=opt_converged,
        final_energy_hartree=energy,
        frequencies_cm1=frequencies,
        final_gibbs_free_energy_hartree=gibbs,
        thermal_correction_gibbs_hartree=correction,
        imaginary_frequencies_cm1=imaginary,
        warning=warning,
    )


_S2_PATTERN = re.compile(r"Expectation value of <S\*\*2>\s*:\s*([-+]?\d+(?:\.\d*)?)", re.IGNORECASE)


def parse_spin_expectation(path: Path | str) -> float | None:
    """Return the last unrestricted <S**2> expectation value printed by ORCA, if any."""
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise ORCAError(f"Cannot read ORCA output {path}: {exc}") from exc
    matches = _S2_PATTERN.findall(text)
    return float(matches[-1]) if matches else None


_RESOURCE_LINE = re.compile(r"^\s*%(?:pal|maxcore)\b.*$", re.IGNORECASE | re.MULTILINE)


def scientific_input_text(text: str) -> str:
    """ORCA input text with resource-only lines (%pal, %maxcore) removed."""
    normalized = text.replace("\r\n", "\n").replace("\r", "\n")
    return "\n".join(line for line in normalized.split("\n") if not _RESOURCE_LINE.match(line))


def replace_with_retry(source: Path, target: Path, attempts: int = 50, delay: float = 0.1) -> None:
    """Atomic ``source.replace(target)`` that tolerates brief Windows sharing violations.

    On Windows the rename fails with PermissionError while another process (antivirus,
    search indexer, a GUI page reading the file) has the target open for a moment.
    """
    for attempt in range(attempts):
        try:
            source.replace(target)
            return
        except PermissionError:
            if attempt == attempts - 1:
                raise
            time.sleep(delay)


def _write_checkpoint(path: Path, data: dict) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    replace_with_retry(temporary, path)


def _read_checkpoint(path: Path) -> dict:
    if not path.exists():
        return {"stages": {}}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {"stages": {}}


def _last_xyz(output_base: Path, source_xyz: Path, output_file: Path) -> Path:
    candidate = output_base.with_suffix(".xyz")
    try:
        parsed = parse_xyz(candidate)
        if parsed.counts != parse_xyz(source_xyz).counts:
            raise ORCAError(f"Optimized XYZ atom composition differs from input: {candidate}")
        return candidate
    except StructureError as exc:
        raise ORCAError(f"ORCA did not produce a valid optimized XYZ file {candidate}: {exc}") from exc


def stage_fingerprints(
    *,
    geometry_hash: str,
    expected_input: str,
    species_label: str,
    charge: int,
    multiplicity: int,
    stage: str,
    method: dict,
    solvent: str | None,
    temperature_K: float,
    nprocs: int,
    memory_mb: int,
    orca_version: str,
) -> tuple[str, str]:
    """Return the (exact, scientific) checkpoint fingerprints of one ORCA stage.

    Every quantity that changes the chemistry is hashed: input geometry, charge, spin
    multiplicity, stage, method (functional, basis, dispersion, ...), solvent, temperature,
    ORCA version and parser schema, plus the rendered ORCA input itself. The scientific
    fingerprint is identical except that CPU-core and MaxCore settings are excluded; it is
    used only when resource-only changes are explicitly allowed. The hash layout must not
    change, otherwise existing checkpoints would silently stop being reused.
    """
    common = {
        "species": species_label,
        "charge": charge,
        "multiplicity": multiplicity,
        "stage": stage,
        "method": method,
        "solvent": solvent,
        "temperature": temperature_K,
        "orca_version": orca_version,
        "parser_schema_version": _PARSER_SCHEMA_VERSION,
    }
    exact = hashlib.sha256(
        (
            geometry_hash
            + expected_input
            + json.dumps({**common, "nprocs": nprocs, "memory": memory_mb}, sort_keys=True)
        ).encode()
    ).hexdigest()
    scientific = hashlib.sha256(
        (geometry_hash + scientific_input_text(expected_input) + json.dumps(common, sort_keys=True)).encode()
    ).hexdigest()
    return exact, scientific


def _run_stage(
    *,
    executable: Path,
    config: ProjectConfig,
    species_label: str,
    stage: str,
    geometry_source: Path,
    species_root: Path,
    nprocs: int,
    checkpoint: dict,
    checkpoint_path: Path,
    logger: logging.Logger,
    orca_version: str,
    allow_resource_only_changes: bool = False,
) -> tuple[ORCAResult, Path]:
    species = config.species[species_label]
    method = config.methods.optimization_frequency if stage == "opt_freq" else config.methods.single_point
    expected_input = render_input(
        stage=stage,
        config=config,
        charge=species.charge,
        multiplicity=species.multiplicity,
        geometry_file=Path("geometry.xyz"),
        nprocs=nprocs,
    ).replace("\r\n", "\n").replace("\r", "\n")
    geometry_hash = hashlib.sha256(geometry_source.read_bytes()).hexdigest()
    stage_fingerprint, scientific_fingerprint = stage_fingerprints(
        geometry_hash=geometry_hash,
        expected_input=expected_input,
        species_label=species_label,
        charge=species.charge,
        multiplicity=species.multiplicity,
        stage=stage,
        method=method.model_dump(),
        solvent=config.conditions.solvent,
        temperature_K=config.conditions.temperature_K,
        nprocs=nprocs,
        memory_mb=config.resources.max_memory_mb_per_process,
        orca_version=orca_version,
    )
    prior = checkpoint["stages"].get(stage, {})
    exact_match = prior.get("fingerprint") == stage_fingerprint
    scientific_match = (
        allow_resource_only_changes
        and prior.get("scientific_fingerprint") is not None
        and prior.get("scientific_fingerprint") == scientific_fingerprint
    )
    if prior.get("status") == "completed" and (exact_match or scientific_match):
        try:
            input_file = Path(prior["input_file"])
            output_file = Path(prior["output_file"])
            geometry_file = input_file.parent / "geometry.xyz"
            if not (input_file.is_file() and output_file.is_file() and geometry_file.is_file()):
                raise ORCAError("checkpoint input, output, or geometry is missing")
            if exact_match:
                if input_file.read_bytes() != expected_input.encode("utf-8"):
                    raise ORCAError("checkpoint ORCA input was modified")
            elif scientific_input_text(input_file.read_text(encoding="utf-8")) != scientific_input_text(expected_input):
                raise ORCAError("checkpoint ORCA input differs scientifically from requested input")
            if prior.get("input_sha256") != hashlib.sha256(input_file.read_bytes()).hexdigest():
                raise ORCAError("checkpoint ORCA input hash does not match")
            if prior.get("output_sha256") != hashlib.sha256(output_file.read_bytes()).hexdigest():
                raise ORCAError("checkpoint ORCA output was modified")
            if prior.get("geometry_sha256") != hashlib.sha256(geometry_file.read_bytes()).hexdigest():
                raise ORCAError("checkpoint input geometry was modified")
            if geometry_file.read_bytes() != geometry_source.read_bytes():
                raise ORCAError("checkpoint input geometry differs from requested geometry")
            output_text = output_file.read_text(encoding="utf-8", errors="replace")
            version_match = _VERSION_PATTERN.search(output_text)
            if not version_match or ".".join(version_match.groups()) != orca_version:
                raise ORCAError("checkpoint output ORCA version does not match")
            result = parse_output(
                output_file,
                stage=stage,
                reference_energy_hartree=prior.get("reference_energy_hartree"),
            )
            optimized = Path(prior["optimized_xyz"]) if prior.get("optimized_xyz") else geometry_source
            if not optimized.exists():
                raise ORCAError("checkpoint optimized geometry is missing")
            if stage == "opt_freq" and prior.get("optimized_geometry_sha256") != hashlib.sha256(optimized.read_bytes()).hexdigest():
                raise ORCAError("checkpoint optimized geometry was modified")
            if not result.normal_termination or not result.scf_converged:
                raise ORCAError("checkpoint output failed convergence validation")
            if stage == "opt_freq" and not result.optimization_converged:
                raise ORCAError("checkpoint geometry optimization did not converge")
            if result.final_energy_hartree != prior.get("result", {}).get("final_energy_hartree"):
                raise ORCAError("checkpoint parsed energy differs from recorded result")
            logger.info(
                "%s %s: reusing verified checkpoint%s", species_label, stage,
                "" if exact_match else " (only CPU/memory resource settings differ)",
            )
            return result, optimized
        except (ORCAError, OSError):
            logger.warning("%s %s checkpoint failed validation; recalculating", species_label, stage)

    stage_root = species_root / stage
    stage_root.mkdir(parents=True, exist_ok=True)
    attempts = sorted(stage_root.glob("attempt_*"))
    attempt_number = (int(attempts[-1].name.split("_")[-1]) + 1) if attempts else 1
    final_attempt_number = attempt_number + config.resources.max_retries
    last_error: Exception | None = None
    while attempt_number <= final_attempt_number:
        attempt_dir = stage_root / f"attempt_{attempt_number:03d}"
        attempt_dir.mkdir(parents=True, exist_ok=False)
        preserved_input = attempt_dir / "geometry.xyz"
        shutil.copy2(geometry_source, preserved_input)
        input_path = attempt_dir / "job.inp"
        output_path = attempt_dir / "job.out"
        input_path.write_bytes(expected_input.encode("utf-8"))
        checkpoint["stages"][stage] = {
            "status": "running",
            "attempt": attempt_number,
            "fingerprint": stage_fingerprint,
            "input_file": str(input_path),
            "output_file": str(output_path),
            "started_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        }
        _write_checkpoint(checkpoint_path, checkpoint)
        logger.info("%s %s attempt %d started", species_label, stage, attempt_number)
        try:
            with output_path.open("w", encoding="utf-8", errors="replace") as stream:
                completed = run_process_tree(
                    [str(executable), input_path.name],
                    cwd=attempt_dir,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    timeout=config.resources.execution_timeout_seconds,
                    check=False,
                )
            if completed.returncode != 0:
                raise ORCAError(f"ORCA exited with status {completed.returncode}; see {output_path}")
            reference_energy = None
            if stage == "opt_freq":
                # Frequencies are evaluated at the optimized geometry; use the final
                # energy reported by the combined optimization/frequency job.
                parsed_text = output_path.read_text(encoding="utf-8", errors="replace")
                energy_matches = _ENERGY_PATTERN.findall(parsed_text)
                reference_energy = float(energy_matches[-1]) if energy_matches else None
            result = parse_output(
                output_path,
                stage=stage,
                reference_energy_hartree=reference_energy,
            )
            if result.warning:
                logger.warning("%s %s: %s", species_label, stage, result.warning)
            optimized_xyz = None
            if stage == "opt_freq":
                optimized_xyz = _last_xyz(attempt_dir / "job", preserved_input, output_path)
            output_text = output_path.read_text(encoding="utf-8", errors="replace")
            version_match = _VERSION_PATTERN.search(output_text)
            if not version_match or ".".join(version_match.groups()) != orca_version:
                raise ORCAError(f"ORCA output version does not match detected version {orca_version}")
            checkpoint["stages"][stage] = {
                "status": "completed",
                "attempt": attempt_number,
                "fingerprint": stage_fingerprint,
                "input_file": str(input_path),
                "output_file": str(output_path),
                "optimized_xyz": str(optimized_xyz) if optimized_xyz else None,
                "reference_energy_hartree": reference_energy,
                "result": asdict(result),
                "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
                "output_sha256": hashlib.sha256(output_path.read_bytes()).hexdigest(),
                "geometry_sha256": hashlib.sha256(preserved_input.read_bytes()).hexdigest(),
                "optimized_geometry_sha256": hashlib.sha256(optimized_xyz.read_bytes()).hexdigest() if optimized_xyz else None,
                "completed_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            }
            if allow_resource_only_changes:
                checkpoint["stages"][stage]["scientific_fingerprint"] = scientific_fingerprint
            _write_checkpoint(checkpoint_path, checkpoint)
            return result, optimized_xyz or geometry_source
        except (subprocess.TimeoutExpired, ProcessCleanupError) as exc:
            # A timeout is not retried: the same input would time out again. The process
            # tree (including MPI children) has already been killed by run_process_tree.
            message = (
                f"{species_label} {stage} exceeded execution timeout of "
                f"{config.resources.execution_timeout_seconds} seconds; partial output preserved at {output_path}"
            )
            if isinstance(exc, ProcessCleanupError):
                message += f"; WARNING: {exc}"
            checkpoint["stages"][stage] = {
                "status": "failed",
                "attempt": attempt_number,
                "fingerprint": stage_fingerprint,
                "input_file": str(input_path),
                "output_file": str(output_path),
                "error": message,
            }
            _write_checkpoint(checkpoint_path, checkpoint)
            logger.error("%s", message)
            raise ORCAError(message) from exc
        except (ORCAError, OSError, subprocess.SubprocessError) as exc:
            last_error = exc
            checkpoint["stages"][stage] = {
                "status": "failed",
                "attempt": attempt_number,
                "fingerprint": stage_fingerprint,
                "input_file": str(input_path),
                "output_file": str(output_path),
                "error": str(exc),
            }
            _write_checkpoint(checkpoint_path, checkpoint)
            logger.exception("%s %s attempt %d failed", species_label, stage, attempt_number)
            attempt_number += 1
    attempts_this_run = config.resources.max_retries + 1
    raise ORCAError(f"{species_label} {stage} failed after {attempts_this_run} attempt(s): {last_error}")


def _run_species(
    label: str,
    executable: Path,
    config: ProjectConfig,
    output_dir: Path,
    nprocs: int,
    logger: logging.Logger,
    orca_version: str,
    allow_resource_only_changes: bool = False,
) -> dict:
    species = config.species[label]
    root = output_dir / label
    root.mkdir(parents=True, exist_ok=True)
    original_xyz = root / "original.xyz"
    if not original_xyz.exists():
        shutil.copy2(species.xyz, original_xyz)
    checkpoint_path = root / "checkpoint.json"
    checkpoint = _read_checkpoint(checkpoint_path)
    checkpoint["species"] = label
    checkpoint["charge"] = species.charge
    checkpoint["multiplicity"] = species.multiplicity
    opt_result, optimized_xyz = _run_stage(
        executable=executable,
        config=config,
        species_label=label,
        stage="opt_freq",
        geometry_source=original_xyz,
        species_root=root,
        nprocs=nprocs,
        checkpoint=checkpoint,
        checkpoint_path=checkpoint_path,
        logger=logger,
        orca_version=orca_version,
        allow_resource_only_changes=allow_resource_only_changes,
    )
    sp_geometry = root / "single_point" / "geometry.xyz"
    sp_geometry.parent.mkdir(parents=True, exist_ok=True)
    if not sp_geometry.exists() or sp_geometry.read_bytes() != optimized_xyz.read_bytes():
        shutil.copy2(optimized_xyz, sp_geometry)
    sp_result, _ = _run_stage(
        executable=executable,
        config=config,
        species_label=label,
        stage="single_point",
        geometry_source=sp_geometry,
        species_root=root,
        nprocs=nprocs,
        checkpoint=checkpoint,
        checkpoint_path=checkpoint_path,
        logger=logger,
        orca_version=orca_version,
        allow_resource_only_changes=allow_resource_only_changes,
    )
    correction = opt_result.thermal_correction_gibbs_hartree
    if correction is None:
        raise ORCAError(f"{label} frequency result lacks a Gibbs thermal correction")
    gibbs = sp_result.final_energy_hartree + correction
    checkpoint["solution_phase_gibbs_estimate"] = {
        "energy_hartree": gibbs,
        "energy_kJ_mol": gibbs * HARTREE_TO_KJ_PER_MOL,
        "definition": "SP electronic energy + (Freq Gibbs energy - Opt/Freq electronic energy)",
        "not_an_electrochemical_potential": True,
    }
    _write_checkpoint(checkpoint_path, checkpoint)
    return {
        "charge": species.charge,
        "multiplicity": species.multiplicity,
        "original_xyz": str(original_xyz),
        "optimized_xyz": str(optimized_xyz),
        "opt_freq": asdict(opt_result),
        "single_point": asdict(sp_result),
        "solution_phase_gibbs_estimate": checkpoint["solution_phase_gibbs_estimate"],
        "checkpoint": str(checkpoint_path),
        "status": "completed",
    }


def run_orca_workflow(config: ProjectConfig, output_dir: Path | str, logger: logging.Logger) -> dict:
    """Run/checkpoint ORCA calculations for both explicit species, without E0 calibration."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    executable = detect_orca(config.orca.executable)
    version = check_orca_version(executable, config.orca.minimum_version)
    logger.info("ORCA executable: %s (version %s)", executable, version)
    parallel = config.resources.max_parallel_calculations
    nprocs = max(1, config.resources.cpu_cores // parallel)
    if parallel == 1:
        species_results = {
            label: _run_species(label, executable, config, output_path, nprocs, logger, version)
            for label in ("ox", "red")
        }
    else:
        with ThreadPoolExecutor(max_workers=parallel, thread_name_prefix="orca-species") as pool:
            futures = {
                label: pool.submit(_run_species, label, executable, config, output_path, nprocs, logger, version)
                for label in ("ox", "red")
            }
            species_results = {label: futures[label].result() for label in ("ox", "red")}
    return {
        "status": "completed",
        "orca_executable": str(executable),
        "orca_version": version,
        "cpu_cores_total": config.resources.cpu_cores,
        "parallel_calculations": parallel,
        "cpu_cores_per_calculation": nprocs,
        "maxcore_mb_per_orca_core": config.resources.max_memory_mb_per_process,
        "species": species_results,
        "thermodynamics_mode": "dft_single_species_energies",
        "potential_calculated": False,
        "reason": "Electrochemical reference calibration and potential assembly are Phase 3.",
    }
