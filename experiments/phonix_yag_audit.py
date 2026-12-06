"""Reproduce the YAG phonon-lifetime screen from Phonix tar archives.

The archive is read in place; no members are extracted. q-point weights from
Y3Al5O12.result already include irreducible-star multiplicity, so the CSV
multiplicity column must not be multiplied into the weights a second time.
"""

import csv
import hashlib
import json
import math
import re
import sys
import tarfile
from pathlib import Path

CM1_TO_MEV = 0.12398419843320026
RTA_TAU_PS_CM1 = 2.654418729
BAND_MIN_MEV = 49.0
BAND_MAX_MEV = 51.0
ISOTOPE_OUTLIER_CM1 = 1e3
MESHES = ("5x5x5", "6x6x6", "7x7x7")
TEMPERATURES_K = (300, 500)
ARCHIVE_NAMES = {"unrelaxed": "mp-3050.tar.gz", "volume_relaxed": "mp-3050-volrelax.tar.gz"}
ARCHIVE_DIR = Path.home() / "workdata" / "phonix-yag-issue6-20261206"


def _section_lines(text, name):
    marker = f"#{name}"
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if line.strip() == marker:
            end_marker = f"#END {name}"
            for end in range(index + 1, len(lines)):
                if lines[end].strip() == end_marker:
                    return lines[index + 1:end]
            raise ValueError(f"unterminated {name} section")
    raise ValueError(f"missing {name} section")


def parse_qpoint_weights(result_text):
    """Return irreducible q-point weights from the KPOINT section."""
    weights = {}
    for line in _section_lines(result_text, "KPOINT"):
        match = re.match(
            r"\s*(\d+):\s+([-+\d.eE]+)\s+([-+\d.eE]+)\s+"
            r"([-+\d.eE]+)\s+([-+\d.eE]+)",
            line,
        )
        if match:
            qpoint = int(match.group(1))
            weights[qpoint] = float(match.group(5))
    if not weights or any(not math.isfinite(value) or value <= 0 for value in weights.values()):
        raise ValueError("positive finite q-point weights required")
    return weights


def parse_temperature_grid(result_text):
    """Expand ANPHON start/end/step temperature declaration."""
    values = []
    for line in _section_lines(result_text, "TEMPERATURE"):
        if line.strip():
            values = [float(value) for value in line.split()]
            break
    if len(values) != 3:
        raise ValueError("temperature section must contain start, end and step")
    start, end, step = values
    if not all(math.isfinite(value) for value in values) or step <= 0 or end < start:
        raise ValueError("invalid temperature grid")
    count_float = (end - start) / step
    count = round(count_float)
    if not math.isclose(count_float, count, rel_tol=0, abs_tol=1e-9):
        raise ValueError("temperature grid does not land on its declared endpoint")
    return tuple(start + index * step for index in range(count + 1))


def parse_gamma_blocks(result_text):
    """Return per-mode three-phonon linewidths over temperature."""
    lines = result_text.splitlines()
    blocks = {}
    index = 0
    while index < len(lines):
        if lines[index].strip() != "#GAMMA_EACH":
            index += 1
            continue
        if index + 3 >= len(lines):
            raise ValueError("truncated GAMMA_EACH block")
        key_fields = lines[index + 1].split()
        if len(key_fields) < 2:
            raise ValueError("invalid GAMMA_EACH mode key")
        key = (int(key_fields[0]), int(key_fields[1]))
        values = []
        end = index + 4
        while end < len(lines) and lines[end].strip() != "#END GAMMA_EACH":
            try:
                values.append(float(lines[end].strip()))
            except ValueError:
                pass
            end += 1
        if end == len(lines):
            raise ValueError("unterminated GAMMA_EACH block")
        if key in blocks or not values or not all(math.isfinite(value) and value >= 0 for value in values):
            raise ValueError(f"invalid or duplicate GAMMA_EACH block {key}")
        blocks[key] = tuple(values)
        index = end + 1
    if not blocks:
        raise ValueError("no GAMMA_EACH blocks found")
    return blocks


def parse_isotope_linewidths(isotope_text):
    """Return Gamma_iso in cm^-1 keyed by (irreducible q-point, branch)."""
    linewidths = {}
    pattern = re.compile(
        r"\s*(\d+)\s+(\d+)\s+([-+\d.eE]+)\s+([-+\d.eE]+)\s*$"
    )
    for line in isotope_text.splitlines():
        match = pattern.match(line)
        if not match:
            continue
        key = (int(match.group(1)), int(match.group(2)))
        value = float(match.group(4))
        if not math.isfinite(value) or value < 0 or key in linewidths:
            raise ValueError(f"invalid or duplicate isotope linewidth {key}")
        linewidths[key] = value
    if not linewidths:
        raise ValueError("no isotope linewidth rows found")
    return linewidths


def weighted_median(pairs):
    """Return a weighted median for (value, positive weight) pairs."""
    ordered = sorted(
        (value, weight)
        for value, weight in pairs
        if math.isfinite(value) and math.isfinite(weight) and weight > 0
    )
    if not ordered:
        raise ValueError("at least one finite value with positive weight required")
    half_weight = sum(weight for _, weight in ordered) / 2
    accumulated = 0.0
    for value, weight in ordered:
        accumulated += weight
        if accumulated >= half_weight:
            return value
    return ordered[-1][0]


def _weighted_mean(pairs):
    valid = [
        (value, weight)
        for value, weight in pairs
        if math.isfinite(value) and math.isfinite(weight) and weight > 0
    ]
    total_weight = sum(weight for _, weight in valid)
    if not valid or total_weight <= 0:
        raise ValueError("at least one finite value with positive weight required")
    return sum(value * weight for value, weight in valid) / total_weight


def summarize_band_rows(
    csv_text,
    *,
    qpoint_weights,
    gamma3_by_mode,
    isotope_by_mode,
    temperature_index,
    temperature_k,
):
    """Summarize 49–51 meV mode lifetimes using q-point weights exactly once."""
    reader = csv.DictReader(line for line in csv_text.splitlines() if not line.startswith("#"))
    required = {"ik", "is", "frequency[cm^-1]", "lifetime[ps]"}
    if not required.issubset(reader.fieldnames or ()):
        raise ValueError("tau CSV is missing required columns")

    all_pairs = []
    clean_pairs = []
    three_phonon_pairs = []
    outlier_qpoints = set()
    outlier_count = 0
    zero_3ph_count = 0
    energies = []
    for row in reader:
        frequency_mev = float(row["frequency[cm^-1]"]) * CM1_TO_MEV
        if not BAND_MIN_MEV <= frequency_mev <= BAND_MAX_MEV:
            continue
        key = (int(row["ik"]), int(row["is"]))
        qpoint = key[0]
        if qpoint not in qpoint_weights or key not in gamma3_by_mode or key not in isotope_by_mode:
            raise ValueError(f"missing source data for mode {key}")
        tau_ps = float(row["lifetime[ps]"])
        gamma3_values = gamma3_by_mode[key]
        if not 0 <= temperature_index < len(gamma3_values):
            raise ValueError(f"missing three-phonon linewidth at {temperature_k} K for {key}")
        gamma3 = gamma3_values[temperature_index]
        gamma_iso = isotope_by_mode[key]
        weight = qpoint_weights[qpoint]
        if not math.isfinite(tau_ps) or tau_ps <= 0 or gamma3 < 0:
            raise ValueError(f"invalid lifetime or three-phonon linewidth for {key}")
        all_pairs.append((tau_ps, weight))
        if gamma3 > 0:
            three_phonon_pairs.append((RTA_TAU_PS_CM1 / gamma3, weight))
        else:
            zero_3ph_count += 1
        energies.append(frequency_mev)
        if gamma_iso > ISOTOPE_OUTLIER_CM1:
            outlier_count += 1
            outlier_qpoints.add(qpoint)
        else:
            clean_pairs.append((tau_ps, weight))

    if not all_pairs:
        raise ValueError(f"no modes in {BAND_MIN_MEV}-{BAND_MAX_MEV} meV at {temperature_k} K")
    return {
        "temperature_k": temperature_k,
        "band_mev": [BAND_MIN_MEV, BAND_MAX_MEV],
        "rows": len(all_pairs),
        "q_weighted_median_lifetime_ps": weighted_median(all_pairs),
        "q_weighted_mean_lifetime_ps": _weighted_mean(all_pairs),
        "q_weighted_median_clean_isotope_ps": (
            weighted_median(clean_pairs) if clean_pairs else None
        ),
        "q_weighted_median_3ph_only_ps": (
            weighted_median(three_phonon_pairs) if zero_3ph_count == 0 else None
        ),
        "zero_3ph_linewidth_rows": zero_3ph_count,
        "anomalous_isotope_threshold_cm1": ISOTOPE_OUTLIER_CM1,
        "anomalous_isotope_rows": outlier_count,
        "anomalous_qpoints": sorted(outlier_qpoints),
        "frequency_range_mev": [min(energies), max(energies)],
    }


def _read_member(archive, suffix):
    matches = [name for name in archive.getnames() if name.endswith(suffix)]
    if len(matches) != 1:
        raise ValueError(f"expected one archive member ending {suffix!r}, found {len(matches)}")
    stream = archive.extractfile(matches[0])
    if stream is None:
        raise ValueError(f"archive member is unreadable: {matches[0]}")
    return stream.read().decode("utf-8", errors="replace")


def summarize_mesh(archive, mesh):
    base = f"/kappa/3ph_lasso/{mesh}/"
    result_text = _read_member(archive, base + "Y3Al5O12.result")
    isotope_text = _read_member(archive, base + "Y3Al5O12.self_isotope")
    qpoint_weights = parse_qpoint_weights(result_text)
    temperature_grid = parse_temperature_grid(result_text)
    gamma3_by_mode = parse_gamma_blocks(result_text)
    isotope_by_mode = parse_isotope_linewidths(isotope_text)
    if not math.isclose(sum(qpoint_weights.values()), 1.0, rel_tol=0, abs_tol=5e-5):
        raise ValueError(f"q-point weights for {mesh} do not sum to one")

    temperatures = {}
    for temperature_k in TEMPERATURES_K:
        try:
            temperature_index = temperature_grid.index(float(temperature_k))
        except ValueError as exc:
            raise ValueError(f"temperature {temperature_k} K absent from {mesh}") from exc
        csv_text = _read_member(archive, base + f"tau_{temperature_k}K.csv")
        temperatures[str(temperature_k)] = summarize_band_rows(
            csv_text,
            qpoint_weights=qpoint_weights,
            gamma3_by_mode=gamma3_by_mode,
            isotope_by_mode=isotope_by_mode,
            temperature_index=temperature_index,
            temperature_k=temperature_k,
        )
    return {
        "qpoints": len(qpoint_weights),
        "qpoint_weight_sum": sum(qpoint_weights.values()),
        "temperatures": temperatures,
    }


def _resolve_archive(archive_dir, archive_name):
    root = Path(archive_dir).resolve(strict=True)
    if not root.is_dir() or archive_name not in ARCHIVE_NAMES.values():
        raise ValueError("archive directory and allowlisted archive name required")
    path = (root / archive_name).resolve(strict=True)
    if not path.is_relative_to(root) or not path.is_file() or path.suffixes[-2:] != [".tar", ".gz"]:
        raise ValueError("archive must be a regular tar.gz file inside the selected archive directory")
    return path


def _sha256(archive_dir, archive_name):
    path = _resolve_archive(archive_dir, archive_name)
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def summarize_archive(archive_dir, archive_name, variant):
    path = _resolve_archive(archive_dir, archive_name)
    with tarfile.open(path, mode="r:gz") as archive:
        meshes = {mesh: summarize_mesh(archive, mesh) for mesh in MESHES}
    return {
        "variant": variant,
        "archive_name": path.name,
        "archive_sha256": _sha256(archive_dir, archive_name),
        "meshes": meshes,
    }


def run():
    return {
        "schema": 1,
        "source": "Phonix v2026.03.28.1",
        "material": "Y3Al5O12 (YAG), mp-3050",
        "calculation": "3ph_lasso RTA with isotope linewidths",
        "variants": {
            "unrelaxed": summarize_archive(ARCHIVE_DIR, ARCHIVE_NAMES["unrelaxed"], "unrelaxed"),
            "volume_relaxed": summarize_archive(ARCHIVE_DIR, ARCHIVE_NAMES["volume_relaxed"], "volume_relaxed"),
        },
        "limitations": [
            "The archive has three-phonon LASSO data only; no four-phonon result was present.",
            "RTA mode lifetimes are first-order proxies for mode-to-bath relaxation, not direct measurements of tau_v.",
            "A small set of extremely large isotope linewidths is flagged for alternate-smearing and mesh audit.",
            "The undoped YAG host is not a calibrated Yb:YAG emitter; q/branch coupling and mode overlap remain unknown.",
            "The CSV MFP[nm] column is documented by Phonix as having a 1000x error and is not used.",
        ],
    }


def main(argv=None):
    arguments = sys.argv[1:] if argv is None else list(argv)
    if arguments:
        raise SystemExit(
            "This fixed Phonix audit accepts no path arguments; place the two allowlisted archives in ~/workdata/phonix-yag-issue6-20261206."
        )
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
