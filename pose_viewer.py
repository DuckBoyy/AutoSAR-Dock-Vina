import os
import platform
import shutil
import subprocess

from pathlib import Path


def is_wsl():
    """
    Detect WSL.
    """

    try:

        release = (
            platform.uname()
            .release
            .lower()
        )

        version = (
            platform.uname()
            .version
            .lower()
        )

        return (
            "microsoft" in release
            or "microsoft" in version
            or "wsl" in release
        )

    except Exception:

        return False


def create_pymol_script(
    receptor_file,
    pose_file,
    script_file,
    flexible_receptor=None,
    view_session=None,
):
    """
    Create a PyMOL PML script.

    The script loads:

        rigid receptor
        optional flexible receptor
        docked ligand

    and sets a useful initial view.
    """

    receptor_file = str(
        receptor_file
    )

    pose_file = str(
        pose_file
    )

    flexible_receptor = (
        str(flexible_receptor)
        if flexible_receptor
        else None
    )

    script_file = Path(
        script_file
    )

    lines = ["reinitialize"]
    if view_session:
        lines.append(f'load "{view_session}"')
    else:
        lines.append(f'load "{receptor_file}", receptor')
        if flexible_receptor:
            lines.extend([
                f'load "{flexible_receptor}", flexible_receptor',
            ])
    lines.append(f'load "{pose_file}", ligand')
    if view_session:
        lines.extend([
            "show sticks, ligand",
            "set stick_radius, 0.18, ligand",
            "zoom ligand, 12",
            "bg_color white",
        ])
    else:
        lines.extend([
            "hide everything, all",
            "show cartoon, receptor",
            "show sticks, ligand",
            "set stick_radius, 0.18, ligand",
            "zoom ligand, 12",
            "bg_color white",
        ])
        if flexible_receptor:
            lines.append("show sticks, flexible_receptor")

    script_file.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    return script_file


def create_pymol_ensemble_script(
    receptor_file,
    poses,
    script_file,
    flexible_receptor=None,
    session_file=None,
    selected_pose=None,
    view_session=None,
):
    """Create one PyMOL scene containing separately selectable scored poses."""
    script_file = Path(script_file)
    lines = ["reinitialize"]
    if view_session:
        lines.append(f'load "{Path(view_session)}"')
    else:
        lines.extend([
            f'load "{Path(receptor_file)}", receptor',
            "hide everything, all",
            "show cartoon, receptor",
        ])
    if flexible_receptor and not view_session:
        lines.extend([
            f'load "{Path(flexible_receptor)}", flexible_receptor',
            "show sticks, flexible_receptor",
        ])

    pose_objects = []
    for index, item in enumerate(poses, start=1):
        score = item.get("score")
        try:
            score_label = f"{float(score):.2f}"
        except (TypeError, ValueError):
            score_label = "unknown"
        object_score = score_label.replace("-", "m").replace(".", "p")
        pose_number = item.get("pose", index)
        object_name = f"pose_{int(pose_number):02d}_score_{object_score}"
        pose_objects.append((pose_number, object_name))
        lines.extend([
            f'load "{Path(item["file"])}", {object_name}',
            f"show sticks, {object_name}",
        ])

    active_pose = selected_pose if selected_pose is not None else pose_objects[0][0]
    if all(int(pose_number) != int(active_pose) for pose_number, _ in pose_objects):
        active_pose = pose_objects[0][0]
    active_object = pose_objects[0][1]
    for pose_number, object_name in pose_objects:
        if int(pose_number) == int(active_pose):
            active_object = object_name
            lines.append(f"enable {object_name}")
        else:
            lines.append(f"disable {object_name}")
    if active_object:
        lines.append(f"zoom {active_object}, 12")
    lines.append("bg_color white")
    if session_file:
        lines.append(f'save "{Path(session_file)}"')
    script_file.write_text("\n".join(lines), encoding="utf-8")
    return script_file


def find_linux_pymol(configured_path=None):
    """Resolve PyMOL from an optional path or the active Linux environment."""
    if configured_path:
        candidate = Path(configured_path).expanduser()
        if candidate.is_file():
            return str(candidate)
        found = shutil.which(str(configured_path))
        if found:
            return found
    return shutil.which("pymol")


def find_windows_pymol():
    """Find PyMOL in common native Windows installation locations."""
    possible_paths = [
        Path(r"C:\Program Files\PyMOL\PyMOL.exe"),
        Path(r"C:\Program Files (x86)\PyMOL\PyMOL.exe"),
        Path(r"C:\Program Files\Schrodinger\PyMOL\PyMOL.exe"),
    ]
    return next((str(path) for path in possible_paths if path.is_file()), None)


def launch_pymol(
    receptor_file,
    pose_file,
    flexible_receptor=None,
    pymol_path=None,
    view_session=None,
):
    """
    Launch PyMOL with the selected docking result.

    Supports Linux (including WSLg) and native Windows.
    """

    receptor_file = Path(
        receptor_file
    )

    pose_file = Path(
        pose_file
    )

    if view_session:
        view_session = Path(view_session).expanduser()
        if not view_session.is_file():
            raise RuntimeError(
                f"PyMOL view session does not exist:\n{view_session}"
            )

    if not receptor_file.exists():

        raise RuntimeError(
            "Receptor file does not exist:\n"
            f"{receptor_file}"
        )

    if not pose_file.exists():

        raise RuntimeError(
            "Docked pose file does not exist:\n"
            f"{pose_file}"
        )

    if flexible_receptor:

        flexible_receptor = Path(
            flexible_receptor
        )

        if not flexible_receptor.exists():

            flexible_receptor = None

    script_file = pose_file.with_suffix(
        ".pml"
    )

    # ------------------------------------------------------
    # WSL runs the Linux PyMOL from the active WSL environment.
    # ------------------------------------------------------

    if is_wsl():

        pymol_executable = find_linux_pymol(pymol_path)

        if not pymol_executable:
            raise RuntimeError(
                "Linux PyMOL could not be found. Activate the Conda environment "
                "that contains PyMOL, then confirm `which pymol` returns a path."
            )

        create_pymol_script(
            receptor_file,
            pose_file,
            script_file,
            flexible_receptor,
            view_session,
        )

        subprocess.Popen([pymol_executable, str(script_file)])

        return

    # ------------------------------------------------------
    # Native Windows
    # ------------------------------------------------------

    if os.name == "nt":

        if not pymol_path:

            pymol_path = find_windows_pymol()

        if not pymol_path:

            pymol_path = "pymol"

        create_pymol_script(
            receptor_file,
            pose_file,
            script_file,
            flexible_receptor,
            view_session,
        )

        subprocess.Popen(
            [

                pymol_path,

                str(script_file),

            ]
        )

        return

    # ------------------------------------------------------
    # Native Linux
    # ------------------------------------------------------

    if not pymol_path:
        pymol_path = shutil.which("pymol")

    if not pymol_path:
        raise RuntimeError(
            "Linux PyMOL could not be found. Activate its environment or configure its executable path."
        )

    create_pymol_script(
        receptor_file,
        pose_file,
        script_file,
        flexible_receptor,
        view_session,
    )

    subprocess.Popen(
        [

            pymol_path,

            str(script_file),

        ]
    )


def launch_pymol_ensemble(
    receptor_file,
    poses,
    flexible_receptor=None,
    pymol_path=None,
    selected_pose=None,
    view_session=None,
):
    """Open multiple scored poses together in one PyMOL session."""
    receptor_file = Path(receptor_file)
    if not receptor_file.is_file():
        raise RuntimeError(f"Receptor file does not exist:\n{receptor_file}")
    if view_session:
        view_session = Path(view_session).expanduser()
        if not view_session.is_file():
            raise RuntimeError(f"PyMOL view session does not exist:\n{view_session}")
    poses = list(poses)
    if not poses:
        raise RuntimeError("No poses were provided for PyMOL.")
    for item in poses:
        item["file"] = Path(item["file"])
        if not item["file"].is_file():
            raise RuntimeError(f"Docked pose file does not exist:\n{item['file']}")
    if flexible_receptor:
        flexible_receptor = Path(flexible_receptor)
        if not flexible_receptor.is_file():
            flexible_receptor = None

    first_pose = poses[0]["file"]
    script_file = first_pose.with_name(f"{first_pose.stem}_all_poses.pml")
    session_file = script_file.with_suffix(".pse")
    create_pymol_ensemble_script(
        receptor_file,
        poses,
        script_file,
        flexible_receptor=flexible_receptor,
        session_file=session_file,
        selected_pose=selected_pose,
        view_session=view_session,
    )

    if is_wsl() or os.name != "nt":
        executable = find_linux_pymol(pymol_path)
        if not executable:
            raise RuntimeError(
                "Linux PyMOL could not be found. Activate its Conda environment "
                "or configure the Linux executable path."
            )
    else:
        executable = pymol_path or find_windows_pymol() or "pymol"
    subprocess.Popen([executable, str(script_file)])
    return str(session_file)
