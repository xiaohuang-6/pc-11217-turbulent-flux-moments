#!/usr/bin/env python3
"""Fail-closed adversarial tamper tests for PC-11217 verification suite."""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify  # noqa: E402


def run_tamper_tests() -> None:
    src_data = Path(__file__).resolve().parent / "data"
    cases = []

    def mutate_clark(d):
        d["theory"]["clark_theorem"]["E_Pi2_over_J2_3"] = "43/225"

    def mutate_2loop(d):
        d["theory"]["k41_2loop_convergence"]["1e-05_1e+05"]["sharp_f"]["total"] += 0.25

    def mutate_edqnm_sign(d):
        d["fft"]["fft_edqnm_N64"]["filters"]["gauss_q6"]["lap_mean_flux"] = -0.1

    def mutate_edqnm_hier(d):
        d["fft"]["fft_edqnm_N96"]["filters"]["sharp_f_q8"]["lap_skew_calibrated_eps1"] = 99.0

    def mutate_forensic(d):
        d["theory"]["forensic_2004_fig4"][0]["violation_factor"] = 1.0

    def mutate_buzz_cs(d):
        # Push H1 P-SFS flatness below S^2 + 1
        d["buzz"]["fig7b.pdf"]["PSFS_barPi"][0][1] = 2.0

    def mutate_h1_box(d):
        d["theory"]["h1_finite_box_psfs"]["12"]["total"] += 0.5

    cases = [
        ("clark_rational_44_225_corrupted", mutate_clark),
        ("k41_2loop_sharp_f_shifted", mutate_2loop),
        ("edqnm_laplace_flux_sign_flipped", mutate_edqnm_sign),
        ("edqnm_skewness_hierarchy_inverted", mutate_edqnm_hier),
        ("forensic_cs_violation_factor_forged", mutate_forensic),
        ("buzzicotti_h1_cs_violated", mutate_buzz_cs),
        ("h1_finite_box_psfs_corrupted", mutate_h1_box),
    ]

    caught = 0
    for name, fn in cases:
        with tempfile.TemporaryDirectory() as td:
            tpath = Path(td)
            shutil.copy2(src_data / "theory_results.json", tpath / "theory_results.json")
            shutil.copy2(src_data / "edqnm_fft_results.json", tpath / "edqnm_fft_results.json")
            shutil.copy2(src_data / "buzzicotti_1706_h1.json", tpath / "buzzicotti_1706_h1.json")
            bundle = {
                "theory": json.loads((tpath / "theory_results.json").read_text(encoding="utf-8")),
                "fft": json.loads((tpath / "edqnm_fft_results.json").read_text(encoding="utf-8")),
                "buzz": json.loads((tpath / "buzzicotti_1706_h1.json").read_text(encoding="utf-8")),
            }
            fn(bundle)
            (tpath / "theory_results.json").write_text(json.dumps(bundle["theory"]), encoding="utf-8")
            (tpath / "edqnm_fft_results.json").write_text(json.dumps(bundle["fft"]), encoding="utf-8")
            (tpath / "buzzicotti_1706_h1.json").write_text(json.dumps(bundle["buzz"]), encoding="utf-8")
            failed = False
            try:
                verify.verify_all(tpath)
            except AssertionError:
                failed = True
            assert failed, f"Tamper test FAILED to catch: {name}"
            caught += 1
            print(f"[TAMPER {caught}/{len(cases)}] REJECTED as expected: {name}")
    print(f"TAMPER_TESTS_REJECTED={caught}/{len(cases)}")


if __name__ == "__main__":
    run_tamper_tests()
