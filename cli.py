"""Headless command-line tools for AutoSAR Dock projects."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import os
import re
import subprocess
import sys
from pathlib import Path

from rdkit import Chem

from .docking import DockingEngine, pose_file_stems, safe_filename
from .project import GlobalDockingConfigLibrary, Project


def _openbabel_plugin_dirs():
    """Find likely Open Babel plugin directories inside the active Conda env."""
    roots = []
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        roots.extend((Path(prefix) / "lib" / "openbabel", Path(prefix) / "lib64" / "openbabel"))
    roots.extend((Path(sys.prefix) / "lib" / "openbabel", Path(sys.prefix) / "lib64" / "openbabel"))

    found = []
    seen = set()
    for root in roots:
        if not root.is_dir():
            continue
        candidates = [root, *(path for path in root.iterdir() if path.is_dir())]
        for candidate in candidates:
            resolved = str(candidate.resolve())
            if resolved in seen:
                continue
            seen.add(resolved)
            if any(candidate.glob("*.so*")) or any(candidate.glob("*.dylib")):
                found.append(candidate)
    return found


def _check_openbabel(executable):
    """Validate SDF/PDBQT plugins and set BABEL_LIBDIR when Conda omitted it."""
    attempts = []
    configured = os.environ.get("BABEL_LIBDIR")
    if configured:
        attempts.append((configured, "configured"))
    attempts.extend((str(path), "discovered") for path in _openbabel_plugin_dirs())
    attempts.append((None, "default"))

    output = ""
    tried = set()
    for plugin_dir, source in attempts:
        if plugin_dir in tried:
            continue
        tried.add(plugin_dir)
        env = os.environ.copy()
        if plugin_dir:
            env["BABEL_LIBDIR"] = plugin_dir
        else:
            env.pop("BABEL_LIBDIR", None)
        try:
            result = subprocess.run(
                [str(executable), "-L", "formats"],
                capture_output=True,
                text=True,
                timeout=30,
                env=env,
            )
        except (FileNotFoundError, subprocess.TimeoutExpired, OSError) as exc:
            raise RuntimeError(f"Could not start Open Babel executable '{executable}': {exc}") from exc

        output = f"{result.stdout}\n{result.stderr}"
        output_lower = output.lower()
        has_required_formats = all(
            re.search(rf"^\s*{fmt}\b", output, flags=re.IGNORECASE | re.MULTILINE)
            for fmt in ("sdf", "pdbqt")
        )
        plugin_error = "unable to find openbabel plugins" in output_lower
        if result.returncode == 0 and has_required_formats and not plugin_error:
            if plugin_dir:
                os.environ["BABEL_LIBDIR"] = plugin_dir
            return

    detail = output.strip().splitlines()
    detail = "\n".join(detail[:8]) if detail else "Open Babel returned no format list."
    raise RuntimeError(
        "Open Babel is installed but its SDF/PDBQT format plugins could not be loaded. "
        "The campaign was stopped before docking any ligands.\n"
        f"Executable: {executable}\n"
        "Tried BABEL_LIBDIR paths from the active Conda environment.\n"
        "Check `obabel -L formats` and set BABEL_LIBDIR to the directory containing "
        "the Open Babel plugin .so files.\n"
        f"Open Babel output:\n{detail}"
    )


def _configurations(project):
    """Return the named configurations available to the desktop campaign UI."""
    configs = {}

    candidates = []
    if project.active_config:
        candidates.append(project.active_config)
    candidates.extend(project.docking_configs or [])

    try:
        global_configs = GlobalDockingConfigLibrary()
        candidates.extend(
            global_configs.get(name)
            for name in global_configs.names()
        )
    except Exception:
        # A headless cluster may not have the user's desktop global library.
        pass

    for index, raw_config in enumerate(candidates, start=1):
        config = dict(raw_config)
        name = str(
            config.get("name")
            or config.get("target_name")
            or f"Project Configuration {index}"
        ).strip()
        if name:
            configs[name] = config
    return configs


def _run_docking_job(job):
    """Prepare and dock one ligand; project.json is saved by the parent thread."""
    compound_id, target_name, config, molecule, output_dir, compound_name, pose_dir, pose_name = job
    engine = DockingEngine(config)
    output_name = f"{compound_name}_{compound_id}"
    ligand_file = engine.prepare_ligand(molecule, output_name, output_dir)
    return engine.dock(ligand_file, output_name, output_dir, pose_dir, pose_name)


def _list_project(project, configs):
    print("Docking configurations:")
    if not configs:
        print("  (none found)")
    for name, config in configs.items():
        receptor = config.get("receptor") or "(receptor not set)"
        print(f"  {name}  |  receptor: {receptor}")

    print("\nCompounds:")
    if not project.compounds:
        print("  (none found)")
    for compound_id, compound in project.compounds.items():
        state = "structure ready" if compound.get("mol") is not None or compound.get("smiles") else "no usable structure"
        print(f"  {compound_id}  |  {compound.get('name', compound_id)}  |  {state}")


def _parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="autosardock-cli",
        description=(
            "Run AutoSAR Dock campaigns without opening Tkinter. "
            "Project files and docking results use the standard AutoSAR Dock format."
        ),
    )
    parser.add_argument(
        "--project",
        required=True,
        help="Path to a project folder containing project.json.",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List project compounds and available docking configurations, then exit.",
    )
    parser.add_argument(
        "--config",
        action="append",
        dest="configs",
        metavar="NAME",
        help="Configuration name to run; may be supplied more than once.",
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--compound",
        action="append",
        dest="compounds",
        metavar="ID",
        help="Compound ID to dock; may be supplied more than once.",
    )
    selection.add_argument(
        "--all-compounds",
        action="store_true",
        help="Dock every project compound with a usable structure.",
    )
    parser.add_argument(
        "--receptor",
        help="Override the receptor PDBQT path (useful when moving projects to a cluster).",
    )
    parser.add_argument(
        "--flex-receptor",
        help="Override the flexible-residue PDBQT path for flexible docking.",
    )
    parser.add_argument(
        "--vina",
        help="Override the Vina executable path; defaults to the saved setting or 'vina'.",
    )
    parser.add_argument(
        "--obabel",
        help="Override the Open Babel executable path; defaults to the saved setting or 'obabel'.",
    )
    parser.add_argument(
        "--cpu",
        type=int,
        help="Vina CPU threads per ligand (keep workers × CPU within the cluster allocation).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Number of independent ligand docking jobs to run concurrently on this node (default: 1).",
    )
    parser.add_argument(
        "--redo",
        action="store_true",
        help="Redock compounds that already have a result for the chosen target.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show the jobs that would run without preparing ligands or changing the project.",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = _parse_args(argv)
    if args.workers < 1:
        print("--workers must be a positive integer.", file=sys.stderr)
        return 2
    if args.cpu is not None and args.cpu < 1:
        print("--cpu must be a positive integer.", file=sys.stderr)
        return 2
    project_dir = Path(args.project).expanduser().resolve()
    project = Project()

    try:
        project.open(project_dir)
    except Exception as exc:
        print(f"Could not open AutoSAR Dock project: {exc}", file=sys.stderr)
        return 2

    configs = _configurations(project)
    if args.list:
        _list_project(project, configs)
        return 0

    if not configs:
        print(
            "No saved docking configuration is available. Open the project in AutoSAR Dock, "
            "save a project docking configuration, then copy the project to the cluster.",
            file=sys.stderr,
        )
        return 2

    if args.configs:
        missing = [name for name in args.configs if name not in configs]
        if missing:
            print(
                f"Unknown configuration(s): {', '.join(missing)}. Available: {', '.join(configs)}",
                file=sys.stderr,
            )
            return 2
        chosen_configs = [(name, configs[name]) for name in dict.fromkeys(args.configs)]
    elif len(configs) == 1:
        chosen_configs = list(configs.items())
    else:
        print(
            "More than one docking configuration is available. Select one or more with "
            "--config NAME. Available: " + ", ".join(configs),
            file=sys.stderr,
        )
        return 2

    if args.all_compounds:
        compound_ids = list(project.compounds)
    elif args.compounds:
        compound_ids = list(dict.fromkeys(args.compounds))
    else:
        print("Choose compounds with --compound ID or specify --all-compounds.", file=sys.stderr)
        return 2

    unknown_ids = [compound_id for compound_id in compound_ids if compound_id not in project.compounds]
    if unknown_ids:
        print(f"Unknown compound ID(s): {', '.join(unknown_ids)}", file=sys.stderr)
        return 2

    jobs = []
    skipped = 0
    missing_structure = []
    for target_name, original_config in chosen_configs:
        for compound_id in compound_ids:
            compound = project.compounds[compound_id]
            molecule = compound.get("mol")
            if molecule is None and compound.get("smiles"):
                molecule = Chem.MolFromSmiles(compound["smiles"])
            if molecule is None:
                missing_structure.append(compound_id)
                continue
            if not args.redo and project.compound_docked_to_target(compound_id, target_name):
                skipped += 1
                continue

            config = dict(original_config)
            config["name"] = target_name
            config["target_name"] = target_name
            if args.receptor:
                config["receptor"] = str(Path(args.receptor).expanduser().resolve())
            if args.flex_receptor:
                config["flex_receptor"] = str(Path(args.flex_receptor).expanduser().resolve())
            if args.vina:
                config["vina"] = args.vina
            if args.obabel:
                config["obabel"] = args.obabel
            if args.cpu is not None:
                config["cpu"] = args.cpu
            elif args.workers > 1:
                # Avoid each parallel Vina process attempting to use all cores.
                config["cpu"] = 1
            jobs.append((compound_id, target_name, config, molecule))

    print(f"Project: {project_dir}")
    print(f"Selected compounds: {len(compound_ids)}")
    print(f"Selected configurations: {', '.join(name for name, _ in chosen_configs)}")
    print(f"Jobs to run: {len(jobs)}; already docked and skipped: {skipped}")
    print(f"Concurrent workers: {args.workers}; Vina CPUs per worker: {args.cpu or (1 if args.workers > 1 else 'auto/configured')}")
    if missing_structure:
        print(f"Skipped without usable structure: {', '.join(sorted(set(missing_structure)))}")
    if args.dry_run:
        for compound_id, target_name, config, _ in jobs:
            compound = project.compounds[compound_id]
            print(f"  {compound_id} ({compound.get('name', compound_id)}) -> {target_name} | {config.get('receptor')}")
        return 0
    if not jobs:
        print("No docking jobs remain.")
        return 0

    checked_executables = set()
    try:
        for _, _, config, _ in jobs:
            executable = str(config.get("obabel", "obabel"))
            if executable not in checked_executables:
                _check_openbabel(executable)
                checked_executables.add(executable)
    except RuntimeError as exc:
        print(f"Open Babel preflight failed:\n{exc}", file=sys.stderr)
        return 2

    completed = 0
    failures = []
    work = []
    pose_stems = pose_file_stems(project.compounds)
    for compound_id, target_name, config, molecule in jobs:
        compound = project.compounds[compound_id]
        compound_name = str(compound.get("name") or compound_id)
        output_dir = project_dir / "docking_results" / safe_filename(target_name)
        pose_dir = project_dir / "Docking poses" / safe_filename(target_name)
        work.append((compound_id, target_name, config, molecule, output_dir, compound_name, pose_dir, pose_stems[compound_id]))

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        job_iter = iter(work)
        pending = {}

        def submit_next():
            try:
                job = next(job_iter)
            except StopIteration:
                return False
            pending[pool.submit(_run_docking_job, job)] = job
            return True

        for _ in range(min(args.workers, len(work))):
            submit_next()

        while pending:
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in finished:
                compound_id, target_name, _, _, _, compound_name, _, _ = pending.pop(future)
                done = completed + len(failures) + 1
                print(f"[{done}/{len(jobs)}] Finished {compound_id} ({compound_name}) against {target_name}.", flush=True)
                try:
                    result = future.result()
                    # Only the main thread writes project.json, preventing concurrent
                    # workers from overwriting one another's docking records.
                    project.set_docking_result(
                        compound_id,
                        target_name,
                        result["score"],
                        result.get("poses_file"),
                        result.get("log_file"),
                        result.get("pose_scores"),
                    )
                    completed += 1
                    print(f"  Best score: {result['score']:.3f} kcal/mol; poses: {result.get('poses_file')}", flush=True)
                except Exception as exc:
                    failures.append((compound_id, target_name, str(exc)))
                    print(f"  FAILED: {exc}", file=sys.stderr, flush=True)
                submit_next()

    print(f"\nCampaign complete: {completed}/{len(jobs)} docking job(s) succeeded; {len(failures)} failed.")
    print(f"Project results saved in: {project_dir / 'project.json'}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
