"""Plot Phase Diagram with stoichiometry-based entry filtering"""

import os
import json
import re
from typing import Optional
from dataclasses import dataclass, field, asdict
import yaml
import numpy as np
from scipy.spatial import HalfspaceIntersection
import matplotlib.pyplot as plt
from ase import Atoms
from ase.io import read
from rich.progress import Progress, BarColumn, TextColumn, TimeElapsedColumn
from gg.utils import (
    extract_final_energy_from_oszicar,
    parse_ase_log,
    get_area,
    NoReasonableStructureFound,
)
from gg.reference import ReferenceError, get_ref_coeff  # pylint: disable=redefined-builtin

STATUS_FILE_NAME = "gg_status.json"  # written by Gcbh in every calculation folder


@dataclass(frozen=True)
class PhaseEntry:
    """Entry for phase diagram, with stoichiometry tracking"""

    enid: str  # Identifier for the entry
    energy: float  # Formation energy
    n1: float  # Slope coefficient for species 1
    n2: float  # Slope coefficient for species 2
    stoich: str = field(default=None, compare=False)  # Chemical formula string


def _format_stoich_label(formula):
    """
    Format a chemical formula for matplotlib with numeric counts as subscripts.
    """
    if not formula:
        return formula

    tokens = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if not tokens or "".join(element + count for element, count in tokens) != formula:
        return formula

    parts = []
    for element, count in tokens:
        parts.append(rf"\mathrm{{{element}}}")
        if count:
            parts.append(rf"_{{{count}}}")
    return "$" + "".join(parts) + "$"


def _polygon_area(points) -> float:
    x, y = points[:, 0], points[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


# Adapted from pymatgen's Pourbaix diagram construction
def get_phase_domains(entries, limits=None):
    """Stability domains in the (mu1, mu2) plane.

    The stable phase at (mu1, mu2) minimizes ``Omega_i = energy_i - n1_i mu1 - n2_i mu2``.
    Domains are the facets of the lower envelope of these planes, obtained by a half-space
    intersection inside the box ``limits``.

    Args:
        entries (list[PhaseEntry]): ``energy`` is the grand potential at mu1 = mu2 = 0 (reservoir
            terms of all other species already subtracted), ``n1``/``n2`` the slopes.
        limits (list, optional): [[mu1_min, mu1_max], [mu2_min, mu2_max]]. Defaults to [[-4,0],[-4,0]].
    Returns:
        dict: PhaseEntry -> (N, 2) array of polygon vertices in counter-clockwise order. Entries
        that are never stable inside the box are omitted.
    """
    if limits is None:
        limits = [[-4, 0], [-4, 0]]
    (x0, x1), (y0, y1) = limits
    if not (x1 > x0 and y1 > y0):
        raise ValueError(f"limits must be increasing, got {limits}")

    # Entries with identical slopes are parallel planes: only the lowest one can be stable and
    # keeping the others would hand qhull degenerate input.
    best = {}
    for entry in entries:
        key = (round(entry.n1, 12), round(entry.n2, 12))
        if key not in best or entry.energy < best[key].energy:
            best[key] = entry
    entries = list(best.values())

    # Omega_i(mu) = E_i - n1_i mu1 - n2_i mu2 ;  half-space: n1 mu1 + n2 mu2 + G - E <= 0
    planes = np.array([[e.n1, e.n2, 1.0, -e.energy] for e in entries])
    corners = np.array([[x, y] for x in (x0, x1) for y in (y0, y1)])
    center = np.array([(x0 + x1) / 2.0, (y0 + y1) / 2.0])
    omega = lambda pts: np.array([e.energy - e.n1 * pts[:, 0] - e.n2 * pts[:, 1] for e in entries])
    envelope_corners = omega(corners).min(axis=0)  # lower envelope is piecewise linear and concave
    envelope_center = omega(center[None, :]).min(axis=0)[0]
    span = max(1.0, float(np.ptp(omega(corners))))
    g_floor = float(envelope_corners.min()) - span  # strictly below the envelope everywhere in the box
    g_int = 0.5 * (g_floor + float(envelope_center))  # strictly inside: below all planes, above floor

    border_hyperplanes = [
        [-1, 0, 0, x0],
        [1, 0, 0, -x1],
        [0, -1, 0, y0],
        [0, 1, 0, -y1],
        [0, 0, -1, g_floor],
    ]
    hs_hyperplanes = np.vstack([planes, border_hyperplanes])
    hs_int = HalfspaceIntersection(hs_hyperplanes, np.array([center[0], center[1], g_int]))

    domains = {entry: [] for entry in entries}
    for intersection, facet in zip(hs_int.intersections, hs_int.dual_facets):
        for v in facet:
            if v < len(entries):
                domains[entries[v]].append(intersection[:2])

    domain_vertices = {}
    tol = 1e-9 * (x1 - x0) * (y1 - y0)
    for entry, points in domains.items():
        if not points:
            continue
        points = np.unique(np.round(np.array(points), 10), axis=0)  # a vertex belongs to 2+ facets
        if len(points) < 3:
            continue
        center_pt = points.mean(axis=0)
        order = np.argsort(np.arctan2(points[:, 1] - center_pt[1], points[:, 0] - center_pt[0]))
        points = points[order]
        if _polygon_area(points) > tol:  # drop zero-width slivers (ties on a boundary)
            domain_vertices[entry] = points

    return domain_vertices


def phase_diagram_plot(
    stable_domain_vertices,
    limits,
    xlabel="1",
    ylabel="2",
    annotate=False,
    mu=None,
    number_labels=True,
    annotation_style=None,
):
    """
    Args:
        stable_domain_vertices (dict): PhaseEntry → list of vertices
        limits (list): [[xmin,xmax],[ymin,ymax]]
        xlabel (str): x-axis species
        ylabel (str): y-axis species
        annotate (bool): write labels inside the regions
        mu (dict|None): draw reference lines if given
        number_labels (bool): when annotate is True, write numbers
                              instead of full enid and print a legend.
                              Ignored when annotation_style is provided.
        annotation_style (str|None): one of "number", "enid", or "stoich".
                                     Defaults to number_labels behavior.
    """
    if annotation_style is None:
        annotation_style = "number" if number_labels else "enid"
    if annotation_style not in {"number", "enid", "stoich"}:
        raise ValueError(
            'annotation_style must be one of "number", "enid", or "stoich".'
        )

    # --- plot each domain ---------------------------------------------------
    mapping = []
    for idx, (entry, vertices) in enumerate(stable_domain_vertices.items(), start=1):
        center = np.average(vertices, axis=0)
        x, y = np.transpose(np.vstack([vertices, vertices[0]]))
        plt.plot(x, y, "k-")

        if annotate:
            if annotation_style == "number":
                label = str(idx)
            elif annotation_style == "stoich":
                label = _format_stoich_label(entry.stoich) or entry.enid
            else:
                label = entry.enid
            plt.annotate(
                label, center, ha="center", va="center", fontsize=18, color="b"
            ).draggable()
        if annotation_style == "number":
            mapping.append(f"{idx}: {entry.enid}")

    # --- axes limits / labels ----------------------------------------------
    plt.xlim(limits[0][0] + 0.01, limits[0][1] - 0.01)
    plt.ylim(limits[1][0] + 0.01, limits[1][1] - 0.01)
    plt.xlabel(
        f"{xlabel} chemical potential μ({xlabel}) [eV]", fontsize=24, labelpad=20
    )
    plt.ylabel(
        f"{ylabel} chemical potential μ({ylabel}) [eV]", fontsize=24, labelpad=20
    )
    plt.xticks(fontsize=24)
    plt.yticks(fontsize=24)
    plt.tick_params(direction="in", length=10, width=2, top=True, right=True, pad=10)
    plt.tick_params(
        which="minor", direction="in", length=6, width=1, top=True, right=True
    )

    # optional reference lines
    if mu:
        plt.axhline(y=mu[str(ylabel)], color='r', linestyle="--")
        plt.axvline(x=mu[str(xlabel)], color='r', linestyle="--")

    # --- print legend of numbers vs enid ------------------------------------
    if annotate and mapping:
        legend_text = "\n".join(mapping)
        # place it just below the axes; tweak y-offset as needed
        plt.gcf().text(0.01, -0.08, legend_text, ha="left", va="top", fontsize=12)

    # --- figure size / save -------------------------------------------------
    plt.gcf().set_size_inches(15, 8)
    plt.savefig(f"{xlabel}_{ylabel}_phase_diag")


def read_chemical_potential(path):
    """
    Args:
        path (str): Path to YAML file containing chemical potentials

    Returns:
        dict: Mapping species -> chemical potential value
    """
    with open(path, "r", encoding="utf-8") as f:
        input_config = yaml.safe_load(f)
    return input_config["chemical_potential"]


def read_substrate_elements(path):
    """Optional ``substrate_elements`` list of the Gcbh input file (``None`` if absent)."""
    with open(path, "r", encoding="utf-8") as f:
        return (yaml.safe_load(f) or {}).get("substrate_elements")


def get_ref_potential(mu, atoms: Atoms, n1, n2, fixed_elements=None):
    """Split the reservoir term for a two-species phase diagram.

    Returns:
        tuple: (sum_s n_s mu_s over all species except n1, n2 ; slope n1 ; slope n2), so that
        ``Omega(mu1, mu2) = E - ref_sum - slope1 * mu1 - slope2 * mu2``. The reservoir species
        must be linearly independent, otherwise the slopes are not unique.
    """
    if n1 not in mu or n2 not in mu:
        raise RuntimeError(f"{n1} or {n2} not in mu")
    if n1 == n2:
        raise ValueError("The two phase diagram axes must be different species")
    ref_coeff = get_ref_coeff(
        mu, atoms.get_chemical_formula(), fixed_elements=fixed_elements, require_independent=True
    )
    ref_sum = sum(ref_coeff[key] * value for key, value in mu.items() if key not in (n1, n2))
    return ref_sum, ref_coeff[n1], ref_coeff[n2]


def get_vib_correction(atoms: Atoms, vib_corrections: dict) -> float:
    """Calculate vibration correction for an Atoms object.

    Args:
        atoms (ase.Atoms): Structure to analyse.
        vib_corrections (dict): Mapping of modifier name to modifier instance.

    Returns:
        float: Total correction energy.
    """

    if not vib_corrections:
        return 0.0

    corr_sum = 0.0
    a = atoms.copy()
    for _, modifier in vib_corrections.items():
        try:
            ind_to_remove = modifier.get_ind_to_remove_list(a)
        except NoReasonableStructureFound:
            continue
        flattened = {idx for sub in ind_to_remove for idx in sub}
        corr_sum += len(ind_to_remove) * modifier.weight
        del a[[int(i) for i in flattened]]

    return corr_sum


def check_energy_outliers(entries: list[PhaseEntry], threshold: float = 1.5) -> None:
    """
    Check for outlier energies in the entries using IQR method and print warnings.

    Args:
        entries (list[PhaseEntry]): List of phase diagram entries
        threshold (float): Multiplier for IQR to define outlier bounds (default 1.5)
    """
    if len(entries) < 4:
        print("Warning: Not enough entries to reliably detect outliers (need at least 4).")
        return

    energies = [entry.energy for entry in entries]

    # Calculate quartiles
    q1 = np.percentile(energies, 25)
    q3 = np.percentile(energies, 75)
    iqr = q3 - q1

    # Define outlier bounds
    lower_bound = q1 - threshold * iqr
    upper_bound = q3 + threshold * iqr

    outliers = []
    for entry in entries:
        if entry.energy < lower_bound or entry.energy > upper_bound:
            outliers.append(entry)

    if outliers:
        print(f"Warning: Found {len(outliers)} outlier energy entries:")
        for outlier in outliers:
            status = "too low" if outlier.energy < lower_bound else "too high"
            print(f"  - {outlier.enid}: energy = {outlier.energy:.4f} eV (outlier - {status})")
        print(f"Outlier bounds: [{lower_bound:.4f}, {upper_bound:.4f}] eV")
    else:
        print("No energy outliers detected.")


class SkipCalculation(Exception):
    """A calculation folder must not enter a phase diagram (reason in the message)."""


def read_finished_calculation(root, file_type=("OSZICAR", "CONTCAR"), max_fmax=None):
    """Read ``(atoms, energy)`` of one calculation folder, or raise :class:`SkipCalculation`.

    The energy is the FINAL one (it belongs to the stored structure). A folder is rejected if
    ``gg_status.json`` (written by ``Gcbh``) says it did not converge, if the energy is not finite,
    or, when ``max_fmax`` is given and the log has an fmax column, if the last fmax exceeds it.
    """
    en_path, st_path = os.path.join(root, file_type[0]), os.path.join(root, file_type[1])
    status_path = os.path.join(root, STATUS_FILE_NAME)
    if os.path.isfile(status_path):
        with open(status_path, "r", encoding="utf-8") as f:
            status = json.load(f).get("status")
        if status != "converged":
            raise SkipCalculation(f"status is '{status}'")
    fmax = None
    if file_type[0] == "OSZICAR":
        energy = extract_final_energy_from_oszicar(en_path)
    elif file_type[0].endswith(".log"):
        energy, fmax = parse_ase_log(en_path)
    else:
        raise RuntimeError("Unsupported energy file type.")
    if energy is None or not np.isfinite(energy):
        raise SkipCalculation("no finite energy")
    if max_fmax is not None and fmax is not None and fmax > max_fmax:
        raise SkipCalculation(f"fmax {fmax:.3f} > {max_fmax}")
    atoms = read(st_path, format="vasp")
    if not np.all(np.isfinite(atoms.get_positions())):
        raise SkipCalculation("non-finite positions")
    return atoms, float(energy)


def _make_entry(atoms, energy, label, mu, fixed, n1, n2, normalize_key, area_plane, vib_corrections):
    """PhaseEntry of one finished calculation: Omega0 = (E - sum_{s != n1,n2} n_s mu_s + E_vib)
    and slopes n1, n2, all divided by the same normalization (area or atom count)."""
    norm_factor = get_area(atoms, plane=area_plane) if normalize_key == "area" else len(atoms)
    if not norm_factor > 0:
        raise SkipCalculation("zero normalization (area or atom count)")
    ref_sum, n1_slope, n2_slope = get_ref_potential(mu, atoms, n1, n2, fixed)
    vib_corr = get_vib_correction(atoms, vib_corrections)
    stoich = atoms.get_chemical_formula()
    return PhaseEntry(
        enid=label.replace("/", "_") + "_" + str(stoich),
        energy=(energy - ref_sum + vib_corr) / norm_factor,
        n1=n1_slope / norm_factor,
        n2=n2_slope / norm_factor,
        stoich=stoich,
    )


def _keep_lowest(entries_by_stoich, entry):
    existing = entries_by_stoich.get(entry.stoich)
    if existing is None or entry.energy < existing.energy:
        entries_by_stoich[entry.stoich] = entry


def _finish_entries(entries_by_stoich, reference, skipped):
    entries = list(entries_by_stoich.values())
    if skipped:
        print(f"Skipped {len(skipped)} calculation(s) (failed / unconverged / unusable):")
        for root, reason in sorted(skipped.items())[:20]:
            print(f"  - {root}: {reason}")
    # optional reference phase; 0.0 is a legitimate value
    if reference is not None:
        entries.append(PhaseEntry(enid="Reference", energy=float(reference), n1=0.0, n2=0.0))
    print(f"Number of unique entries found: {len(entries)}")
    check_energy_outliers(entries)
    return entries


def get_entries_from_archive(
    n1: str,
    n2: str,
    archive_path="minima",
    mu_path="./input.yaml",
    reference=None,
    vib_corrections=None,
    normalize_by: str = "area",
    area_plane: str = "xy",
):
    """Same entries as :func:`get_entries_from_folders`, read from the minima archive written by
    ``Gcbh`` (``minima.jsonl`` / ``minima.traj``) instead of walking calculation folders.

    Only converged minima with a finite grand potential are in the archive, so no further status
    filtering is needed.
    """
    # imported here: archive pulls in the graph code, which phase diagrams otherwise do not need
    from gg.archive import MinimaArchive  # pylint: disable=import-outside-toplevel

    mu = read_chemical_potential(mu_path)
    fixed = read_substrate_elements(mu_path)
    get_ref_coeff(mu, "", require_independent=True)
    normalize_key = normalize_by.lower()
    if normalize_key not in {"area", "atoms"}:
        raise ValueError('normalize_by must be either "area" or "atoms".')
    archive = MinimaArchive.open_readonly(archive_path)
    entries_by_stoich, skipped = {}, {}
    for record in archive.records:
        if record.get("energy") is None or not np.isfinite(record["energy"]):
            continue
        label = os.path.basename(record.get("folder") or f"record_{record['id']}")
        try:
            new_entry = _make_entry(
                archive.structure(record), record["energy"], label, mu, fixed, n1, n2,
                normalize_key, area_plane, vib_corrections,
            )
        except (SkipCalculation, ReferenceError) as exc:
            skipped[label] = str(exc)
            continue
        _keep_lowest(entries_by_stoich, new_entry)
    return _finish_entries(entries_by_stoich, reference, skipped)


def get_entries_from_folders(
    n1: str,
    n2: str,
    base_folders=("./",),
    mu_path="./input.yaml",
    file_type=("OSZICAR", "CONTCAR"),
    reference=None,
    vib_corrections=None,
    normalize_by: str = "area",
    area_plane: str = "xy",
    max_fmax: Optional[float] = None,
):
    """
    Walk through subdirectories to collect entries, keeping only one per stoichiometry
    (lowest energy) plus an optional reference.

    Args:
        n1, n2 (str): Labels for chemical potentials
        base_folder (str): Root directory for VASP runs
        mu_path (str): Path to YAML file with chemical potentials
        file_type (list): [energy file, structure file]
        reference (float|None): Energy (in the chosen normalization) of an extra reference phase
            with no exchanged species. ``0.0`` is a valid value; ``None`` adds nothing.
        vib_corrections (dict|None): Optional vibration correction modifiers.
        normalize_by (str): Normalization basis; either "area" or "atoms".
        area_plane (str): Plane used for area normalization (e.g., "xy", "yz", "xz").
        max_fmax (float|None): Skip folders whose log reports a larger final fmax.

    Failed, unconverged or non-finite calculations are skipped and counted in the printout.

    Returns:
        List[PhaseEntry]: Filtered entries
    """
    mu = read_chemical_potential(mu_path)
    fixed = read_substrate_elements(mu_path)
    get_ref_coeff(mu, "", require_independent=True)  # configuration error, not a per-folder one
    entries_by_stoich = {}
    skipped = {}

    normalize_key = normalize_by.lower()
    if normalize_key not in {"area", "atoms"}:
        raise ValueError('normalize_by must be either "area" or "atoms".')

    with Progress(
        TextColumn("{task.description}"),
        BarColumn(),
        TextColumn("{task.completed}"),
        TimeElapsedColumn(),
    ) as progress:
        scan_task = progress.add_task(
            "Scanning and processing phase diagram entries", total=None
        )
        for base_folder in base_folders:
            for root, _, files in os.walk(base_folder):
                if file_type[0] not in files or file_type[1] not in files:
                    continue
                progress.advance(scan_task)
                try:
                    atoms, energy = read_finished_calculation(root, file_type, max_fmax)
                    new_entry = _make_entry(
                        atoms, energy, os.path.basename(root), mu, fixed, n1, n2,
                        normalize_key, area_plane, vib_corrections,
                    )
                except (SkipCalculation, ReferenceError) as exc:
                    skipped[root] = str(exc)
                    continue
                _keep_lowest(entries_by_stoich, new_entry)

    return _finish_entries(entries_by_stoich, reference, skipped)


def save_entries(entries, filename: str):
    """
    Save a list of PhaseEntry objects to a JSON file.
    """
    data = [asdict(entry) for entry in entries]
    os.makedirs(os.path.dirname(filename) or ".", exist_ok=True)
    with open(filename, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)


def load_entries(filename: str):
    """
    Load a list of PhaseEntry objects from a JSON file.
    """
    with open(filename, "r", encoding="utf-8") as f:
        data = json.load(f)
    return [PhaseEntry(**d) for d in data]


def plot_phase_diagram_from_run(
    n1: str,
    n2: str,
    limits: Optional[list] = [[-3.5, -1.5], [-1, 0.5]],
    base_folders: Optional[list] = ["./"],
    mu_path: Optional[str] = "./input.yaml",
    file_type: Optional[list] = ["OSZICAR", "CONTCAR"],
    read_from_file: Optional[bool] = False,
    annotate: Optional[bool] = True,
    number_labels: Optional[bool] = True,
    annotation_style: Optional[str] = None,
    vib_corrections: Optional[dict] =None,
    normalize_by: Optional[str] = "area",
    area_plane: Optional[str] = "xy",
    reference: Optional[float] = None,
    max_fmax: Optional[float] = None,
    archive: Optional[str] = None,
):
    """
    Generate and plot a phase diagram from relaxed structures.

    This function automatically scans directories for VASP calculation results,
    processes the entries, and generates a 2D phase diagram.

    Args:
        n1 (str): Chemical species for x-axis
        n2 (str): Chemical species for y-axis
        limits (list, optional): Plot limits [[xmin,xmax],[ymin,ymax]]
        base_folders (list, optional): List of directories to scan for calculations
        mu_path (str, optional): Path to YAML file with chemical potentials
        file_type (list, optional): File types to look for [energy_file, structure_file]
        read_from_file (bool or str, optional): If True/str, load entries from saved JSON file
        annotate (bool, optional): Whether to annotate regions in the plot
        number_labels (bool, optional): Use numeric labels instead of full entry IDs
        annotation_style (str, optional): Annotation label style. Use "number" for
            numeric labels with a legend, "enid" for entry IDs, or "stoich" for
            stoichiometry-only labels.
        vib_corrections (dict, optional): Vibration correction modifiers
        normalize_by (str, optional): Normalize by "area" (default) or "atoms".
        area_plane (str, optional): Plane for area normalization, default "xy".
        reference (float, optional): Energy of an extra reference phase (0.0 is valid).
        max_fmax (float, optional): Skip folders whose log reports a larger final fmax.
        archive (str, optional): Base name of a minima archive (e.g. ``"minima"``): read the
            minima from it instead of walking ``base_folders``.

    Returns:
        None: Saves phase diagram plot and entries JSON file

    Note:
        Automatically checks for energy outliers and prints warnings to console.
        Requires at least 4 entries for reliable outlier detection.
    """
    assert isinstance(base_folders, list), "base_folders must be a list of folder paths."
    assert os.path.isfile(mu_path), f"mu_path does not exist or is not a file: {mu_path}"

    print(f"Generating entries for plotting from {base_folders} folder")
    mu = read_chemical_potential(mu_path)
    assert n1 in mu, f"{n1} was not found in chemical_potential from {mu_path}."
    assert n2 in mu, f"{n2} was not found in chemical_potential from {mu_path}."

    print(f"x-axis is {n1}: {mu[str(n1)]}eV")
    print(f"y-axis is {n2}: {mu[str(n2)]}eV")
    if read_from_file and os.path.isfile(read_from_file):
        print(f"Reading from {read_from_file}")
        entries = load_entries(read_from_file)
    elif archive:
        entries = get_entries_from_archive(
            n1, n2, archive_path=archive, mu_path=mu_path, reference=reference,
            vib_corrections=vib_corrections, normalize_by=normalize_by, area_plane=area_plane,
        )
        save_entries(entries, os.path.join("./", f"entries_{n1}_{n2}.json"))
    else:
        entries = get_entries_from_folders(
            n1,
            n2,
            base_folders=base_folders,
            mu_path=mu_path,
            file_type=file_type,
            vib_corrections=vib_corrections,
            normalize_by=normalize_by,
            area_plane=area_plane,
            reference=reference,
            max_fmax=max_fmax,
        )
        json_path = os.path.join("./", f"entries_{n1}_{n2}.json")
        save_entries(entries, json_path)
    print("Building 2D Hull")
    stable_vertices = get_phase_domains(entries, limits=limits)
    print(f"Plotting with xlabel:{n1} and ylabel:{n2}")
    phase_diagram_plot(
        stable_vertices,
        limits=limits,
        xlabel=n1,
        ylabel=n2,
        annotate=annotate,
        mu=mu,
        number_labels=number_labels,
        annotation_style=annotation_style,
    )

    return
