#!/usr/bin/env python3
"""Step 023c: Download Surface Brightness Evolution Data.

Downloads galaxy surface brightness evolution data for Tolman test:
- Early-type galaxy surface brightness from surveys
- Galaxy evolution compilation data
- Surface brightness vs redshift measurements

Tests the Tolman relation: SB ∝ (1+z)^(-4) in expanding cosmology
TEP predicts deviations from this due to temporal transport effects.
"""

from __future__ import annotations

import hashlib
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

from c0_common import RAW_DIR, TEPLogger, ensure_dirs, print_status, rel, set_step_logger, step_csv_path, step_json_path, write_csv, write_json

STEP_ID = "step_01_04_download_sb"
TIMEOUT_SECONDS = 120

# Data sources for surface brightness evolution.
#
# PROVENANCE REPAIR (issues.md #136, 2026-12-08):
# The previous version of this step carried a 48-row hard-coded
# `published_values` table and presented it as extracted literature data.
# That table is withdrawn as untraceable: the Paper IV combined band
# averages were triplicated onto per-cluster rows; the "Paper II"/"Paper I"
# rows do not correspond to those papers' contents; the Sandage 2010 rows
# misattribute a three-cluster re-reduction to four independent higher-z
# clusters; the Pahre row is not a published quantity; and R/I rows of the
# same galaxies are not independent.  Numerical input now comes ONLY from
# the reviewed provenance file data/provenance/tolman_seed_catalog.json,
# whose rows carry paper/table/band/eta/correction-state citations.
# Downloads below are bibliographic evidence only and must pass content
# validation (the archived 2099-byte AWS WAF challenge pages fail it).
SEED_CATALOG_PATH = Path(__file__).resolve().parents[2] / "data" / "provenance" / "tolman_seed_catalog.json"

SB_SOURCE_MANIFEST = [
    {
        "source_id": "lubin_sandage_2001_full",
        "domain": "surface_brightness",
        "description": "Lubin & Sandage 2001 Tolman surface brightness test series (AJ 121-122) - bibliographic reference; numerical constraints via the reviewed seed catalog",
        "url": "https://ui.adsabs.harvard.edu/abs/2001AJ....122.1084L",
        "target": "lubin_sandage_2001_abstract.html",
        "citation": "Lubin & Sandage 2001a,b,c,d, AJ 121-122 (Tolman Test I-IV)",
        "minimum_bytes": 10000,
        "data_type": "bibliographic_reference",
    },
    {
        "source_id": "sandage_2010",
        "domain": "surface_brightness",
        "description": "Sandage 2010 (AJ 139, 728) re-reduction of the same three HST clusters - evolution-context reference only, never independent clusters",
        "url": "https://ui.adsabs.harvard.edu/abs/2010AJ....139..728S",
        "target": "sandage_2010_abstract.html",
        "citation": "Sandage 2010, AJ 139, 728",
        "minimum_bytes": 10000,
        "data_type": "bibliographic_reference",
    },
    {
        "source_id": "pahre_1996",
        "domain": "surface_brightness",
        "description": "Pahre et al. 1996 (ApJ 456, 79) radius-SB intercept Tolman test - bibliographic reference only; publishes no single-band n summary row",
        "url": "https://ui.adsabs.harvard.edu/abs/1996ApJ...456...79P",
        "target": "pahre_1996_abstract.html",
        "citation": "Pahre et al. 1996, ApJ 456, 79",
        "minimum_bytes": 10000,
        "data_type": "bibliographic_reference",
    },
]


def load_seed_catalog() -> dict:
    """Load the reviewed provenance seed catalog. Hard failure if missing:
    no numerical Tolman input may come from anywhere else (issues.md #136)."""
    import json as _json
    if not SEED_CATALOG_PATH.exists():
        raise FileNotFoundError(
            f"Reviewed Tolman seed catalog missing: {SEED_CATALOG_PATH}. "
            "Refusing to fall back to any hard-coded table (issues.md #136)."
        )
    with open(SEED_CATALOG_PATH) as f:
        return _json.load(f)


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hash of file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_with_retry(url: str, target: Path, max_retries: int = 3) -> tuple[str, str]:
    """Download file with retry logic."""
    request = urllib.request.Request(
        url, 
        headers={
            "User-Agent": "TEP-C0-data-downloader/0.1",
            "Accept": "text/html, text/plain, */*",
        }
    )
    
    for attempt in range(max_retries):
        try:
            temp_target = target.with_suffix(target.suffix + ".tmp")
            with urllib.request.urlopen(request, timeout=TIMEOUT_SECONDS) as response:
                body = response.read()
            temp_target.write_bytes(body)
            temp_target.replace(target)
            return "downloaded", ""
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt < max_retries - 1:
                time.sleep(2 ** attempt)
                continue
            return "failed", str(exc)
    return "failed", "Max retries exceeded"


def extract_sb_from_html(filepath: Path) -> list[dict]:
    """Extract surface brightness data from HTML documentation pages.
    
    Parses NED/HST documentation pages for published surface brightness measurements.
    """
    sb_data = []
    try:
        from html.parser import HTMLParser
        
        class SBHTMLParser(HTMLParser):
            def __init__(self):
                super().__init__()
                self.in_table = False
                self.current_data = []
                self.rows = []
                
            def handle_starttag(self, tag, attrs):
                if tag in ['table', 'tr']:
                    self.in_table = True
                    if tag == 'tr':
                        self.current_data = []
                        
            def handle_endtag(self, tag):
                if tag == 'tr' and len(self.current_data) >= 5:
                    try:
                        z = float(self.current_data[0])
                        sb_ratio = float(self.current_data[1])
                        sb_err = float(self.current_data[2])
                        galaxy_type = str(self.current_data[3])
                        survey = str(self.current_data[4])
                        band = str(self.current_data[5]) if len(self.current_data) > 5 else "unknown"
                        self.rows.append({
                            "z": z, "SB_ratio": sb_ratio, "SB_err": sb_err,
                            "galaxy_type": galaxy_type, "survey": survey, "band": band
                        })
                    except (ValueError, IndexError):
                        pass
                if tag in ['table', 'tr']:
                    self.in_table = False
                    
            def handle_data(self, data):
                if self.in_table:
                    self.current_data.append(data.strip())
        
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
        
        parser = SBHTMLParser()
        parser.feed(content)
        sb_data = parser.rows
        
    except Exception as e:
        print_status(f"Error parsing HTML: {e}", "WARNING")
    
    return sb_data


def generate_lcdm_predicted_sb(z):
    """Generate LCDM predicted surface brightness ratio.
    
    In LCDM: SB_obs/SB_emitted = (1+z)^(-4)
    We return this as the expected ratio.
    """
    return (1 + z) ** (-4)


def generate_tep_predicted_sb(z, Sigma_0=None):
    """Canonical TEP predicted surface brightness ratio.

    The TEP canonical conformal matter metric conserves photon number
    (Liouville), so the bolometric Tolman law is EXACTLY (1+z)^(-4) —
    identical to LCDM. Any deviation must come from a derived non-exact
    transport closure, not from an ad-hoc shear factor. The previous
    implementation added a phenomenological (1+z)^Sigma_0 "temporal shear"
    factor that manufactured a TEP-vs-LCDM difference the theory does not
    predict (issues.md #136, Defender adjudication: the artificial anti-TEP
    chi2 penalty was a theory-encoding artifact).
    """
    return (1 + z) ** (-4)


def run() -> dict:
    """Execute surface brightness data download."""
    logger = TEPLogger(STEP_ID, log_file_path=Path(f"logs/{STEP_ID}.log"))
    set_step_logger(logger)
    print_status(f"Starting {STEP_ID}", "TITLE")
    ensure_dirs()

    rows = []
    downloaded_count = 0
    cached_count = 0
    failed_count = 0
    total_bytes = 0

    for source in SB_SOURCE_MANIFEST:
        target_path = RAW_DIR / source["target"]
        status = "missing"
        error = ""
        
        print_status(f"Processing source: {source['source_id']}", "PROCESS")
        
        try:
            status, error = download_with_retry(source["url"], target_path)
            
            if status == "downloaded":
                print_status(f"Downloaded {source['source_id']}", "SUCCESS")
                downloaded_count += 1
            elif target_path.exists() and target_path.stat().st_size >= source["minimum_bytes"]:
                status = "cached"
                print_status(f"Using cached {source['source_id']}", "SUCCESS")
                cached_count += 1
            else:
                status = "failed"
                failed_count += 1
                print_status(f"Failed to download {source['source_id']}: {error}", "WARNING")
                
        except Exception as exc:
            status = "failed"
            failed_count += 1
            error = str(exc)
            print_status(f"Error processing {source['source_id']}: {error}", "WARNING")

        size_bytes = target_path.stat().st_size if target_path.exists() else 0
        total_bytes += size_bytes

        rows.append({
            "source_id": source["source_id"],
            "domain": source["domain"],
            "status": status,
            "bytes": size_bytes,
            "sha256": sha256_file(target_path) if target_path.exists() else "",
            "raw_path": rel(target_path) if target_path.exists() else "",
            "url": source["url"],
            "citation": source["citation"],
            "data_type": source.get("data_type", "unknown"),
            "download_epoch": int(time.time()),
            "error": error,
        })

    # Build the Tolman input table from the reviewed provenance seed catalog
    # ONLY (issues.md #136). Theory framing: both LCDM (expanding space) and
    # the TEP canonical conformal matter metric predict exact bolometric
    # SB ∝ (1+z)^-4 (geometric Tolman index n = 4) via photon-number
    # conservation. The stale "TEP predicts n ≈ 0 (constant SB)" tired-light
    # framing previously written here is rejected.
    #
    # SB_ratio = SB_obs / SB_n4 = (1+z)^(4-n) is a DETERMINISTIC TRANSFORM of
    # the compressed exponent n, not an independent surface-brightness
    # observable; it is emitted as a labelled diagnostic only.
    seed = load_seed_catalog()
    sb_data = []
    sources_processed = ["tolman_seed_catalog"]

    for row in seed["seed_constraints"]:
        z = float(row["z"])
        n = float(row["n_measured"])
        n_err = float(row["n_err"])
        sb_ratio = (1 + z) ** (4 - n)
        sb_err = sb_ratio * np.log(1 + z) * n_err
        sb_data.append({
            "z": z,
            "SB_ratio": round(sb_ratio, 4),
            "SB_err": round(sb_err, 4),
            "galaxy_type": "early_type",
            "survey": "HST (Paper IV)",
            "band": row["band"],
            "cluster": row["cluster"],
            "n_measured": n,
            "n_err": n_err,
            "reference": row["paper"],
            "petrosian_eta": row["petrosian_eta"],
            "correction_state": row["correction_state"],
            "constraint_type": row["constraint_type"],
            "use_in_fit": bool(row["use_in_fit"]),
            "covariance_notes": row["covariance_notes"],
            "sb_ratio_is_derived_diagnostic": True,
        })
        print_status(
            f"Seed constraint: {row['cluster']} {row['band']}-band n={n}±{n_err} "
            f"({'fit' if row['use_in_fit'] else 'cross-check only'})", "INFO")

    n_fit_rows = sum(1 for d in sb_data if d["use_in_fit"])

    # Downloaded HTML files are bibliographic evidence only; content-validate
    # (archived AWS WAF challenge pages fail) and never parse data from them.
    for source in SB_SOURCE_MANIFEST:
        target_path = RAW_DIR / source["target"]
        if target_path.exists():
            size = target_path.stat().st_size
            ok = size >= source.get("minimum_bytes", 10000)
            print_status(
                f"Bibliographic file {source['target']}: {size} bytes — "
                f"{'accepted as reference' if ok else 'fails content validation (bot-check page); ignored'}",
                "INFO" if ok else "WARNING")

    # Honest data-quality classification: a 3-point single-family seed is a
    # limited traceable consistency sample, never a research-grade
    # redshift-resolving compilation (issues.md #136, adjudication item 1).
    using_synthetic = False
    z_vals = np.array([d["z"] for d in sb_data if d["use_in_fit"]])
    z_range = float(max(z_vals) - min(z_vals)) if len(z_vals) > 1 else 0.0
    data_quality = "limited_traceable_seed"
    
    # Have sufficient real data - process it
    # Add LCDM and TEP predictions for real data
    for d in sb_data:
        z = d["z"]
        d["lcdm_SB_ratio"] = round(generate_lcdm_predicted_sb(z), 6)
        d["tep_SB_ratio"] = round(generate_tep_predicted_sb(z), 6)
        d["deviation_from_lcdm"] = round(d["SB_ratio"] - 1.0, 4)
    
    # Write data to CSV
    sb_csv = RAW_DIR / "surface_brightness_evolution.csv"
    write_csv(sb_csv, sb_data)
    
    # Compute statistics over FIT rows only (never the combined averages,
    # which overlap the cluster-level constraints)
    fit_rows = [d for d in sb_data if d["use_in_fit"]]
    z_vals = np.array([d["z"] for d in fit_rows])
    sb_ratios = np.array([d["SB_ratio"] for d in fit_rows])
    sb_errs = np.array([d["SB_err"] for d in fit_rows])

    # Chi2 vs the exact geometric baseline n = 4 (SB_ratio = 1):
    # identical prediction for LCDM and canonical TEP
    chi2_lcdm = float(np.sum(((sb_ratios - 1.0) / sb_errs) ** 2))
    n_points = len(fit_rows)

    # With 3 seed points spanning z = 0.76-0.92 a redshift-slope fit is not
    # informative; record it as not measurable rather than manufacturing a trend.
    power_law_index = None

    manifest_csv = step_csv_path(STEP_ID)
    write_csv(manifest_csv, rows)

    # Mean Tolman index over fit rows (diagonal errors; R and I bands here
    # are different clusters, so cross-band independence is reasonable — see
    # covariance_notes in the seed catalog)
    n_measured = np.array([d["n_measured"] for d in fit_rows])
    n_weights = 1.0 / np.array([d["n_err"] for d in fit_rows])**2
    n_weighted_mean = float(np.sum(n_measured * n_weights) / np.sum(n_weights))
    n_weighted_err = float(np.sqrt(1.0 / np.sum(n_weights)))

    # Research-grade status may never be awarded from row counts; it requires
    # a validated provenance manifest with covariance, which the 3-point
    # single-family seed does not provide (issues.md #136, adjudication item 1)
    research_grade = False
    
    payload = {
        "step": STEP_ID,
        "description": "Download surface brightness evolution data for Tolman test",
        "status": "completed" if research_grade else "completed_with_warnings",
        "metrics": {
            "source_count": len(SB_SOURCE_MANIFEST),
            "sources_processed": sources_processed,
            "downloaded_source_count": downloaded_count,
            "cached_source_count": cached_count,
            "failed_source_count": failed_count,
            "total_raw_bytes": total_bytes,
            "data_point_count": len(sb_data),
            "using_synthetic_data": using_synthetic,
        },
        "sb_summary": {
            "z_range": [float(min(z_vals)), float(max(z_vals))],
            "n_galaxies": n_points,
            "n_fit_rows": n_fit_rows,
            "n_crosscheck_rows": len(sb_data) - n_fit_rows,
            "n_R_measurements": len([d for d in fit_rows if d["band"] == "R"]),
            "n_I_measurements": len([d for d in fit_rows if d["band"] == "I"]),
            "chi2_vs_geometric_n4": round(chi2_lcdm, 2),
            "power_law_index": None,
            "power_law_note": "redshift-slope fit not measurable on a 3-point seed spanning z=0.76-0.92; not reported",
            "lcdm_expected_index": -4.0,
            "tep_expected_index": -4.0,
            "theory_baseline_note": "geometric Tolman index n = 4 is exact for BOTH LCDM and the canonical TEP conformal matter metric (photon-number conservation); deviations are evolution/systematics-degenerate, not framework discrimination",
            "tolman_index_n": round(n_weighted_mean, 3),
            "tolman_index_n_err": round(n_weighted_err, 3),
        },
        "sources": rows,
        "sb_data": sb_data,
        "seed_provenance": {
            "catalog": str(SEED_CATALOG_PATH.relative_to(Path(__file__).resolve().parents[2])),
            "theory_baseline": seed["theory_baseline"]["statement"],
            "evolution_context": seed["evolution_context"],
            "quarantined_legacy_table": seed["quarantined_legacy_table"],
        },
        "artifacts": {
            "csv": rel(manifest_csv),
            "sb_csv": rel(sb_csv),
        },
        "systematics_documentation": {
            "correction_state": "Seed rows are compressed exponents at fixed Petrosian radius eta=2.0 from Paper IV Tables 5-7; radii under q0=1/2, H0=50 Mattig cosmology (theory-mixing limitation registered in the seed catalog); no passive-evolution, K-correction, or visibility corrections are applied by this pipeline, and none are claimed.",
            "evolution_context": seed["evolution_context"],
            "covariance": "eta=1.7/2.0 entries for the same galaxies are correlated (only eta=2.0 encoded); the two I-band clusters share I-band calibration and evolution systematics; combined band averages overlap cluster-level rows and are excluded from all statistics.",
        },
        "validation": {
            "real_data_available": n_fit_rows >= 1,
            "research_grade": False,
            "data_quality": data_quality,
            "n_points": n_points,
            "z_range": z_range,
            "sources": len(sources_processed),
            "data_source_type": "reviewed_provenance_seed",
            "blockers": [
                "provenance-limited: only 3 traceable cluster-level constraints (Paper IV Tables 5-7, eta=2.0); the withdrawn 48-row table was untraceable (issues.md #136)",
                "evolution-degenerate: n < 4 at face value requires ordinary luminosity evolution of order the values quoted by Paper IV / Sandage 2010; the channel is a consistency guardrail, not a discriminator",
                "theory-mixing caveat: compressed exponents derive from q0=1/2, H0=50 Mattig radii; a self-consistent static-conformal re-reduction is registered as open work",
            ],
            "note": "Research-grade status requires a validated provenance manifest with covariance and a redshift-resolving compilation that does not currently exist in the traceable literature seed. Numerical input is restricted to data/provenance/tolman_seed_catalog.json; the legacy hard-coded 48-row table is quarantined (issues.md #136)."
        },
    }
    
    write_json(step_json_path(STEP_ID), payload)
    print_status(f"Step {STEP_ID} completed: {len(sb_data)} data points", "SUCCESS")
    return payload


if __name__ == "__main__":
    print(run())
